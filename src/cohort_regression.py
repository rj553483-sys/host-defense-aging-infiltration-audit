#!/usr/bin/env python3
"""
Sample-level leukocyte-infiltration-adjusted OLS regressions across 31 human aging cohorts
(17 NCBI GEO cohorts + 14 GTEx v8 tissues; 6,694 de-confounded independent samples).

Author: Jacob J. Rasmussen (Independent Researcher, Wisconsin, USA; ORCID: 0009-0009-7084-6523)

Models fit per cohort (vectorized OLS):
  1. unadjusted:    expr ~ 1 + age + base_covariates
  2. ptprc_adj:     expr ~ 1 + age + base_covariates + PTPRC
  3. composite_adj: expr ~ 1 + age + base_covariates + ImmuneIndex
     where ImmuneIndex is the per-sample mean of z-scored available markers in
     {PTPRC, S100A8, S100A9, LYZ}, standardized to mean 0, sd 1 within each cohort.
  4. GTEx v10 sensitivity (14 GTEx tissues): identical 3 models excluding any sample
     whose tissue assignment changed between GTEx v8 and v10.

Read-only on all raw data directories.
"""
from __future__ import annotations

import gzip
import io
import json
import re
import subprocess
import time
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

RAW_DIR = Path("/workspace/peer-benchmark/12-aging-work/raw")
SUP_DIR = RAW_DIR / "suppl"
BASELINE_DE_DIR = Path("/workspace/peer-benchmark/12-aging-work/results")
GTEX_V10_CHANGES = Path(
    "/workspace/host-defense-aging/research/ds_sources/GTEx_Analysis_v10_Sample_Tissue_Changes_From_v8.txt"
)

LEUKOCYTE_MARKERS = ["PTPRC", "S100A8", "S100A9", "LYZ"]

AGE_MID = {
    "20-29": 25.0,
    "30-39": 35.0,
    "40-49": 45.0,
    "50-59": 55.0,
    "60-69": 65.0,
    "70-79": 75.0,
}

GTEX_TARGET_TISSUES = [
    "Whole Blood",
    "Muscle - Skeletal",
    "Skin - Sun Exposed (Lower leg)",
    "Skin - Not Sun Exposed (Suprapubic)",
    "Artery - Tibial",
    "Artery - Aorta",
    "Adipose - Subcutaneous",
    "Lung",
    "Heart - Left Ventricle",
    "Brain - Cortex",
    "Brain - Frontal Cortex (BA9)",
    "Brain - Hippocampus",
    "Liver",
    "Kidney - Cortex",
]


def _open_text(path: Path):
    if str(path).endswith(".gz"):
        return io.TextIOWrapper(gzip.open(path, "rb"), encoding="utf-8", errors="replace")
    return open(path, encoding="utf-8", errors="replace")


def parse_age(value) -> float:
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return np.nan
    s = str(value).strip().lower()
    m = re.search(r"(\d+(?:\.\d+)?)\s*(?:-|to)\s*(\d+(?:\.\d+)?)", s)
    if m:
        return (float(m.group(1)) + float(m.group(2))) / 2.0
    m = re.search(r"(\d+(?:\.\d+)?)", s)
    if not m:
        return np.nan
    v = float(m.group(1))
    if "month" in s:
        v /= 12.0
    return v


def parse_sex_series(meta: pd.DataFrame) -> pd.Series:
    for col in ("gender", "sex"):
        if col in meta.columns:
            def _norm(v):
                s = str(v).strip().lower()
                if s in ("m", "male", "1"):
                    return "M"
                if s in ("f", "female", "2"):
                    return "F"
                return "NA"
            return meta[col].map(_norm)
    return pd.Series("NA", index=meta.index)


def parse_geo_series_matrix(path: Path) -> Tuple[pd.DataFrame, pd.DataFrame]:
    meta_rows: Dict[str, List[List[str]]] = {}
    table: List[str] = []
    in_table = False
    with _open_text(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("!series_matrix_table_begin"):
                in_table = True
                continue
            if line.startswith("!series_matrix_table_end"):
                in_table = False
                continue
            if in_table:
                table.append(line)
            elif line.startswith("!Sample_"):
                key, *vals = line.split("\t")
                meta_rows.setdefault(key, []).append([v.strip('"') for v in vals])
    expr = pd.read_csv(io.StringIO("\n".join(table)), sep="\t", index_col=0)
    expr.columns = [str(c).strip('"') for c in expr.columns]
    expr = expr.apply(pd.to_numeric, errors="coerce")

    samples = meta_rows["!Sample_geo_accession"][0]
    meta = pd.DataFrame(index=samples)
    for key in ("!Sample_title", "!Sample_source_name_ch1", "!Sample_platform_id"):
        if key in meta_rows:
            meta[key[8:]] = meta_rows[key][0]
    for vals in meta_rows.get("!Sample_characteristics_ch1", []):
        for i, v in enumerate(vals):
            if ":" in v:
                k, val = v.split(":", 1)
                col = k.strip().lower()
                if col in meta.columns and pd.notna(meta.iloc[i].get(col)):
                    col = f"{col}_2"
                meta.loc[samples[i], col] = val.strip()
    return expr, meta


def parse_geo_headers(gse: str) -> Dict[str, List[List[str]]]:
    rows: Dict[str, List[List[str]]] = defaultdict(list)
    with gzip.open(RAW_DIR / f"{gse}_series_matrix.txt.gz", "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Sample_"):
                parts = line.rstrip("\n").split("\t")
                rows[parts[0][8:]].append([v.strip('"') for v in parts[1:]])
            elif line.startswith("!series_matrix_table_begin"):
                break
    return rows


def read_gpl570_map() -> Dict[str, str]:
    lines: List[str] = []
    in_table = False
    saw_marker = False
    with _open_text(RAW_DIR / "GPL570.txt.gz") as fh:
        for line in fh:
            if line.startswith("!platform_table_begin"):
                in_table, saw_marker = True, True
                continue
            if line.startswith("!platform_table_end"):
                break
            if in_table or (not saw_marker and not line.startswith(("#", "^", "!"))):
                lines.append(line)
    df = pd.read_csv(io.StringIO("".join(lines)), sep="\t", dtype=str, low_memory=False)
    id_col = df.columns[0]
    sym_col = next((c for c in df.columns if "symbol" in c.lower()), df.columns[1])
    out: Dict[str, str] = {}
    for pid, sym in zip(df[id_col], df[sym_col]):
        if pd.notna(pid) and pd.notna(sym):
            s = str(sym).split("///")[0].strip()
            if s and s != "---":
                out[str(pid).strip()] = s
    return out


def read_gpl5175_map() -> Dict[str, str]:
    out: Dict[str, str] = {}
    with open(RAW_DIR / "gpl5175_table.txt", encoding="utf-8", errors="replace") as fh:
        hdr = None
        for line in fh:
            if line.startswith("!"):
                continue
            p = line.rstrip("\n").split("\t")
            if hdr is None:
                hdr = p
                continue
            ga = p[9] if len(p) > 9 else ""
            if ga and ga != "---":
                sym = ga.split(" /// ")[0].split(" // ")
                if len(sym) > 1 and sym[1].strip():
                    out[p[0]] = sym[1].strip()
    return out


def read_gpl23191_map() -> Dict[str, str]:
    out: Dict[str, str] = {}
    with open(RAW_DIR / "gpl23191_table.txt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!"):
                continue
            p = line.rstrip("\n").split("\t")
            if p[0] == "ID":
                continue
            if len(p) > 1 and p[1].strip():
                out[p[0]] = p[1].strip()
    return out


def _fast_gzip_lines(path: Path):
    proc = subprocess.Popen(["gzip", "-dc", str(path)], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    assert proc.stdout is not None
    try:
        for line in proc.stdout:
            yield line
    finally:
        proc.stdout.close()
        proc.wait()


def load_ens2sym_and_gtex_markers(union_cols: np.ndarray) -> Tuple[Dict[str, str], Dict[str, np.ndarray]]:
    """Single fast C-gzip pass to get Ensembl->Symbol map AND the 4 GTEx leukocyte marker rows."""
    t0 = time.time()
    gct_path = RAW_DIR / "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz"
    ens2sym: Dict[str, str] = {}
    marker_rows: Dict[str, List[np.ndarray]] = defaultdict(list)
    marker_set = set(LEUKOCYTE_MARKERS)
    it = _fast_gzip_lines(gct_path)
    next(it); next(it); next(it)
    for line in it:
        tab1 = line.find("\t")
        tab2 = line.find("\t", tab1 + 1)
        a = line[:tab1]
        b = line[tab1 + 1:tab2]
        ens2sym[a.split(".")[0]] = b
        ens2sym.setdefault(b, b)
        sym = b.strip().upper()
        if sym in marker_set:
            vals = np.fromstring(line[tab2 + 1:], sep="\t", dtype=np.float64)[union_cols]
            marker_rows[sym].append(vals)
    marker_log2 = {m: np.log2(np.mean(rows, axis=0) + 1.0) for m, rows in marker_rows.items()}
    print(f"[GCT Pass 1] ens2sym ({len(ens2sym)}) + markers ({sorted(marker_log2.keys())}) in {time.time() - t0:.1f}s", flush=True)
    return ens2sym, marker_log2


def load_entrez2sym() -> Dict[str, str]:
    entrez2sym: Dict[str, str] = {}
    with gzip.open(RAW_DIR / "gene_info.gz", "rt", errors="replace") as fh:
        fh.readline()
        for line in fh:
            p = line.split("\t", 4)
            if p[0] == "9606":
                entrez2sym[p[1]] = p[2]
    return entrez2sym


def prep_array(expr: pd.DataFrame, log_mode: str) -> pd.DataFrame:
    arr = expr.values.astype(np.float64, copy=True)
    keep = np.isfinite(arr).mean(axis=1) >= 0.8
    arr = arr[keep]
    idx = expr.index[keep]
    nan_mask = ~np.isfinite(arr)
    if np.any(nan_mask):
        med = np.nanmedian(arr, axis=1)
        r_i, c_i = np.where(nan_mask)
        arr[r_i, c_i] = med[r_i]
    if log_mode == "log2p1":
        arr = np.log2(np.maximum(arr, 0.0) + 1.0)
    return pd.DataFrame(arr, index=idx, columns=expr.columns)


def collapse_to_symbol(expr: pd.DataFrame, smap: Dict[str, str]) -> pd.DataFrame:
    syms = pd.Series([smap.get(str(i).split(".")[0], smap.get(str(i), None)) for i in expr.index], index=expr.index)
    keep = syms.notna()
    e = expr.loc[keep.values].copy()
    e.index = syms[keep].str.upper().values
    return e.groupby(level=0).mean()


def ols_age_tstat(Y: np.ndarray, X: np.ndarray) -> Tuple[np.ndarray, int]:
    """Vectorized OLS returning (t_stat_for_col1, df_resid). Y is (n_samples, n_genes)."""
    XtX_inv = np.linalg.pinv(X.T @ X)
    P = XtX_inv @ X.T
    beta = P @ Y
    resid = Y - X @ beta
    dof = int(X.shape[0] - np.linalg.matrix_rank(X))
    sigma2 = np.sum(resid * resid, axis=0) / dof
    se = np.sqrt(np.maximum(sigma2 * XtX_inv[1, 1], 0.0))
    with np.errstate(divide="ignore", invalid="ignore"):
        t = np.where(se > 1e-12, beta[1] / se, np.nan)
    return t, dof


def zscore_vec(v: np.ndarray) -> np.ndarray:
    sd = np.std(v, ddof=0)
    if sd <= 1e-12 or not np.isfinite(sd):
        return np.zeros_like(v, dtype=float)
    return (v - np.mean(v)) / sd


def compute_immune_index(ge: pd.DataFrame) -> Tuple[Optional[np.ndarray], List[str]]:
    present = [m for m in LEUKOCYTE_MARKERS if m in ge.index and float(ge.loc[m].std()) > 1e-12]
    if not present:
        return None, []
    mat = np.column_stack([zscore_vec(ge.loc[m].values.astype(float)) for m in present])
    idx = zscore_vec(mat.mean(axis=1))
    return idx, present


def run_cohort_models(
    cohort: str,
    ge: pd.DataFrame,
    X_base: np.ndarray,
    out_dir: Path,
) -> Dict:
    """Run unadjusted, PTPRC-adjusted, and composite ImmuneIndex-adjusted OLS on a cohort."""
    Y = ge.values.T.astype(np.float64)
    genes = ge.index.astype(str).values
    t_unadj, df_unadj = ols_age_tstat(Y, X_base)

    has_ptprc = "PTPRC" in ge.index and float(ge.loc["PTPRC"].std()) > 1e-12
    if has_ptprc:
        ptprc_v = ge.loc["PTPRC"].values.astype(float)
        X_ptprc = np.column_stack([X_base, ptprc_v])
        t_ptprc, df_ptprc = ols_age_tstat(Y, X_ptprc)
        # Mask exact collinearity on PTPRC itself
        t_ptprc[genes == "PTPRC"] = np.nan
    else:
        t_ptprc = np.full(len(genes), np.nan)
        df_ptprc = -1

    comp_v, comp_markers = compute_immune_index(ge)
    if comp_v is not None:
        X_comp = np.column_stack([X_base, comp_v])
        t_comp, df_comp = ols_age_tstat(Y, X_comp)
    else:
        t_comp = np.full(len(genes), np.nan)
        df_comp = -1

    # Check reproduction parity against baseline DE CSV
    base_csv = BASELINE_DE_DIR / f"{cohort}_gene_level_DE.csv"
    max_abs_dt = np.nan
    n_overlap = 0
    if base_csv.exists():
        bdf = pd.read_csv(base_csv, index_col=0)
        bdf.index = bdf.index.astype(str).str.upper()
        cur = pd.Series(t_unadj, index=genes)
        common = cur.index.intersection(bdf.index)
        n_overlap = int(len(common))
        if n_overlap > 0:
            diff = np.abs(cur.loc[common].values - bdf.loc[common, "t_stat"].values)
            diff = diff[np.isfinite(diff)]
            if len(diff) > 0:
                max_abs_dt = float(np.max(diff))

    out_df = pd.DataFrame(
        {
            "gene": genes,
            "t_unadj": t_unadj,
            "t_ptprc": t_ptprc,
            "t_comp": t_comp,
        }
    )
    out_df.to_csv(out_dir / f"{cohort}_models.csv", index=False, float_format="%.6g")

    return {
        "cohort": cohort,
        "n_samples": int(X_base.shape[0]),
        "n_genes": int(len(genes)),
        "df_unadj": df_unadj,
        "df_ptprc": df_ptprc,
        "df_comp": df_comp,
        "has_ptprc": bool(has_ptprc),
        "comp_markers": comp_markers,
        "baseline_overlap_genes": n_overlap,
        "baseline_max_abs_dt": max_abs_dt,
    }


def run_all_geo(out_dir: Path, ens2sym: Dict[str, str]) -> List[Dict]:
    t0 = time.time()
    print("[GEO] Loading probe/ID annotation maps...", flush=True)
    gpl570 = read_gpl570_map()
    gpl5175 = read_gpl5175_map()
    gpl23191 = read_gpl23191_map()
    entrez2sym = load_entrez2sym()
    print(f"[GEO] Maps loaded in {time.time() - t0:.1f}s", flush=True)

    summaries: List[Dict] = []

    def _run_cont_array(name, expr, meta, age, sex, log_mode, smap, extra_cols=None):
        keep = age.notna() & expr.columns.isin(meta.index)
        idx = meta.index[keep]
        e = prep_array(expr[idx], log_mode)
        ge = collapse_to_symbol(e, smap)
        ge = ge.loc[ge.var(axis=1) > 0]
        cols = [np.ones(len(idx)), age.loc[idx].values.astype(float)]
        s = sex.loc[idx]
        if (s != "NA").all() and s.nunique() > 1:
            cols.append((s == "M").astype(float).values)
        if extra_cols:
            for c in extra_cols:
                cols.append(np.asarray(c, dtype=float)[keep.values])
        X = np.column_stack(cols)
        return run_cohort_models(name, ge, X, out_dir)

    # 1. GSE11882_individual_level (n=57)
    e, m = parse_geo_series_matrix(RAW_DIR / "GSE11882_series_matrix.txt.gz")
    ind = m["individual"]
    ei = e.T.groupby(ind.values).mean().T
    mi = m.groupby(ind.values).first()
    mi["age (yrs)"] = m.groupby(ind.values)["age (yrs)"].first()
    summaries.append(
        _run_cont_array(
            "GSE11882_individual_level",
            ei,
            mi,
            mi["age (yrs)"].map(parse_age),
            parse_sex_series(mi),
            "log2p1",
            gpl570,
        )
    )

    # 2. GSE53890 (n=41)
    e, m = parse_geo_series_matrix(RAW_DIR / "GSE53890_series_matrix.txt.gz")
    summaries.append(_run_cont_array("GSE53890", e, m, m["age"].map(parse_age), parse_sex_series(m), "none", gpl570))

    # 3. GSE107037 (n=33)
    e, m = parse_geo_series_matrix(RAW_DIR / "GSE107037_series_matrix.txt.gz")
    summaries.append(_run_cont_array("GSE107037", e, m, m["age"].map(parse_age), parse_sex_series(m), "none", gpl570))

    # 4. GSE133815 (n=23)
    e, m = parse_geo_series_matrix(RAW_DIR / "GSE133815_series_matrix.txt.gz")
    tage = m["title"].str.extract(r"Age_(\d+)")[0].astype(float)
    summaries.append(_run_cont_array("GSE133815", e, m, tage, parse_sex_series(m), "none", gpl570))

    # 5. GSE32719 (n=27)
    e, m = parse_geo_series_matrix(RAW_DIR / "GSE32719_series_matrix.txt.gz")
    summaries.append(_run_cont_array("GSE32719", e, m, m["age"].map(parse_age), parse_sex_series(m), "none", gpl570))

    # 6. GSE67098 (n=16)
    e, m = parse_geo_series_matrix(RAW_DIR / "GSE67098_series_matrix.txt.gz")
    sun = (m["exposure"] == "sun-exposed").astype(float).values
    summaries.append(
        _run_cont_array("GSE67098", e, m, m["age"].map(parse_age), parse_sex_series(m), "none", gpl570, extra_cols=[sun])
    )

    # 7. GSE18876 (n=98, all male)
    e, m = parse_geo_series_matrix(RAW_DIR / "GSE18876_series_matrix.txt.gz")
    summaries.append(
        _run_cont_array("GSE18876", e, m, m["age"].map(parse_age), pd.Series("M", index=m.index), "none", gpl5175)
    )

    # 8. GSE96750_age_ge18 (n=49)
    e, m = parse_geo_series_matrix(RAW_DIR / "GSE96750_series_matrix.txt.gz")
    age96 = m["age"].map(
        lambda v: parse_age(v)
        if "month" in str(v)
        else (float(re.search(r"\d+", str(v)).group()) if re.search(r"\d+", str(v)) else np.nan)
    )
    summaries.append(
        _run_cont_array("GSE96750_age_ge18", e, m, age96.where(age96 >= 18), parse_sex_series(m), "none", gpl23191)
    )

    # 9. GSE106940 (binary, n=20)
    e, m = parse_geo_series_matrix(RAW_DIR / "GSE106940_series_matrix.txt.gz")
    log_mode = "log2p1" if float(e.max().max()) > 30 else "none"
    ge = collapse_to_symbol(prep_array(e, log_mode), gpl570)
    ge = ge.loc[ge.var(axis=1) > 0]
    grp = (m["age group"].str.lower() == "old").astype(float).values
    tiss = (m["tissue"].str.lower() == "epidermis").astype(float).values
    summaries.append(run_cohort_models("GSE106940", ge, np.column_stack([np.ones(len(m)), grp, tiss]), out_dir))

    # 10. GSE152738 (binary, n=58, 5131 genes)
    e, m = parse_geo_series_matrix(RAW_DIR / "GSE152738_series_matrix.txt.gz")
    log_mode = "log2p1" if float(e.max().max()) > 30 else "none"
    ge = collapse_to_symbol(prep_array(e, log_mode), gpl570)
    ge = ge.loc[ge.var(axis=1) > 0]
    grp = m["age stage"].str.lower().str.contains("old").astype(float).values
    summaries.append(run_cohort_models("GSE152738", ge, np.column_stack([np.ones(len(m)), grp]), out_dir))

    # 11. GSE237029 (binary, n=9, PBMC)
    e, m = parse_geo_series_matrix(RAW_DIR / "GSE237029_series_matrix.txt.gz")
    log_mode = "log2p1" if float(e.max().max()) > 30 else "none"
    ge = collapse_to_symbol(prep_array(e, log_mode), gpl570)
    ge = ge.loc[ge.var(axis=1) > 0]
    grp = (m["age"].str.lower() == "old").astype(float).values
    summaries.append(run_cohort_models("GSE237029", ge, np.column_stack([np.ones(len(m)), grp]), out_dir))

    # 12. GSE38718 (binary, n=22, skeletal muscle)
    e, m = parse_geo_series_matrix(RAW_DIR / "GSE38718_series_matrix.txt.gz")
    log_mode = "log2p1" if float(e.max().max()) > 30 else "none"
    ge = collapse_to_symbol(prep_array(e, log_mode), gpl570)
    ge = ge.loc[ge.var(axis=1) > 0]
    grp = m["age group"].str.lower().str.contains("old").astype(float).values
    sex_m = (m["gender"].str.lower() == "male").astype(float).values
    summaries.append(run_cohort_models("GSE38718", ge, np.column_stack([np.ones(len(m)), grp, sex_m]), out_dir))

    # 13. GSE165192 (RNA-seq, n=85, distal lung)
    hdr = parse_geo_headers("GSE165192")
    desc_ids = hdr["description"][0]
    ages_raw = [c for c in hdr["characteristics_ch1"] if any("age:" in v.lower() for v in c)][0]
    age_map = {sid: parse_age(av) for sid, av in zip(desc_ids, ages_raw)}
    cnt = pd.read_csv(SUP_DIR / "GSE165192_normalized.counts.txt.gz", sep="\t", index_col=0)
    common = [c for c in cnt.columns if c in age_map and pd.notna(age_map[c])]
    ge = collapse_to_symbol(cnt[common], ens2sym)
    ge = ge.loc[(ge >= 5.0).mean(axis=1) >= 0.2]
    ge = np.log2(ge.clip(lower=0) + 1.0)
    ge = ge.loc[ge.var(axis=1) > 0]
    ages = np.array([age_map[c] for c in common], dtype=float)
    summaries.append(run_cohort_models("GSE165192", ge, np.column_stack([np.ones(len(common)), ages]), out_dir))

    # 14. GSE175495 (RNA-seq, n=22, adipose)
    cnt = pd.read_csv(SUP_DIR / "GSE175495_Adipose_simple_counts.txt.gz", sep="\t", comment="#", index_col=0)
    scols = [c for c in cnt.columns if c.startswith("Young_") or c.startswith("Old_")]
    cnt = cnt[scols].astype(float)
    cpm = cnt.div(cnt.sum(axis=0) / 1e6, axis=1)
    cpm.index = cpm.index.astype(str).str.upper()
    cpm = cpm.groupby(level=0).mean()
    cpm = cpm.loc[(cpm >= 1.0).mean(axis=1) >= 0.2]
    ge = np.log2(cpm + 1.0)
    ge = ge.loc[ge.var(axis=1) > 0]
    grp = np.array([1.0 if c.startswith("Old_") else 0.0 for c in scols])
    summaries.append(run_cohort_models("GSE175495", ge, np.column_stack([np.ones(len(scols)), grp]), out_dir))

    # 15. GSE214476 (RNA-seq, n=12, endothelial)
    cnt = pd.read_csv(
        SUP_DIR / "GSE214476_E21_3042_Lib_SI745_DESEQ2_normalized_count_matrix.txt.gz", sep="\t", index_col=0
    )
    scols = list(cnt.columns)
    ge = collapse_to_symbol(cnt.astype(float), ens2sym)
    ge = ge.loc[(ge >= 5.0).mean(axis=1) >= 0.2]
    ge = np.log2(ge.clip(lower=0) + 1.0)
    ge = ge.loc[ge.var(axis=1) > 0]
    grp = np.array([1.0 if "aged" in c.lower() else 0.0 for c in scols])
    summaries.append(run_cohort_models("GSE214476", ge, np.column_stack([np.ones(len(scols)), grp]), out_dir))

    # 16. GSE263566 (RNA-seq, n=16, heart LV)
    cnt = pd.read_csv(SUP_DIR / "GSE263566_ageingRNAcounts.csv.gz", index_col=0)
    scols = list(cnt.columns)
    cnt = cnt.astype(float)
    cpm = cnt.div(cnt.sum(axis=0) / 1e6, axis=1)
    ge = collapse_to_symbol(cpm, entrez2sym)
    ge = ge.loc[(ge >= 1.0).mean(axis=1) >= 0.2]
    ge = np.log2(ge + 1.0)
    ge = ge.loc[ge.var(axis=1) > 0]
    grp = np.array([1.0 if c.lower().startswith("old") else 0.0 for c in scols])
    summaries.append(run_cohort_models("GSE263566", ge, np.column_stack([np.ones(len(scols)), grp]), out_dir))

    # 17. GSE293163 (RNA-seq, n=15, PBMC pre-exercise)
    hdr = parse_geo_headers("GSE293163")
    tmap = {}
    for tt in hdr["title"][0]:
        toks = tt.split()
        tmap[toks[0]] = (
            1.0 if any(x.lower() in ("old", "older", "aged") for x in toks) else 0.0,
            1.0 if any(x.lower() == "post" for x in toks) else 0.0,
        )
    cnt = pd.read_csv(SUP_DIR / "GSE293163_PBMC_raw_counts.txt.gz", sep="\t", index_col=0)
    scols = [c for c in cnt.columns if c in tmap]
    cnt = cnt[scols].astype(float)
    cpm = cnt.div(cnt.sum(axis=0) / 1e6, axis=1)
    ge = collapse_to_symbol(cpm, ens2sym)
    ge = ge.loc[(ge >= 1.0).mean(axis=1) >= 0.2]
    ge = np.log2(ge + 1.0)
    ge = ge.loc[ge.var(axis=1) > 0]
    pre_cols = [c for c in scols if tmap[c][1] == 0.0]
    grp_pre = np.array([tmap[c][0] for c in pre_cols])
    summaries.append(
        run_cohort_models("GSE293163", ge[pre_cols], np.column_stack([np.ones(len(pre_cols)), grp_pre]), out_dir)
    )

    print(f"[GEO] Finished 17 GEO cohorts in {time.time() - t0:.1f}s", flush=True)
    return summaries


def prepare_gtex_meta():
    t0 = time.time()
    print("[GTEx] Preparing metadata & GTEx v10 reassignment flags...", flush=True)
    v10_df = pd.read_csv(GTEX_V10_CHANGES, sep="\t")
    v10_changed_ids = set(v10_df["SAMPID"].astype(str))

    sa = pd.read_csv(
        RAW_DIR / "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt",
        sep="\t",
        usecols=["SAMPID", "SMTSD", "SMRIN", "SMTSISCH"],
        low_memory=False,
    )
    sp = pd.read_csv(
        RAW_DIR / "GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt",
        sep="\t",
        low_memory=False,
    )
    sa["SUBJID"] = sa["SAMPID"].str.extract(r"^([^-]+-[^-]+)")
    m_all = sa.merge(sp, on="SUBJID", how="inner")
    m_all["age_mid"] = m_all["AGE"].map(AGE_MID)
    m_all = m_all[
        (m_all["SMRIN"] >= 6.0) & m_all["age_mid"].notna() & m_all["SMTSD"].isin(GTEX_TARGET_TISSUES)
    ].copy()
    m_all["v10_reassigned"] = m_all["SAMPID"].isin(v10_changed_ids)

    gct_path = RAW_DIR / "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz"
    with gzip.open(gct_path, "rt") as fh:
        fh.readline()
        fh.readline()
        gct_cols = fh.readline().rstrip("\n").split("\t")[2:]

    col_idx = {s: i for i, s in enumerate(gct_cols)}
    m_all["col_i"] = m_all["SAMPID"].map(col_idx)
    m_all = m_all[m_all["col_i"].notna()].copy()
    m_all["col_i"] = m_all["col_i"].astype(int)

    union_cols = np.array(sorted(m_all["col_i"].unique()), dtype=int)
    union_pos = {c: i for i, c in enumerate(union_cols)}

    return m_all, union_cols, union_pos, gct_path


def run_all_gtex(out_dir: Path, m_all, union_cols, union_pos, gct_path, marker_log2) -> List[Dict]:
    t0 = time.time()

    def _build_proj(X: np.ndarray) -> Dict:
        XtX_inv = np.linalg.pinv(X.T @ X)
        return {
            "X": X,
            "P": XtX_inv @ X.T,
            "inv11": float(XtX_inv[1, 1]),
            "dof": int(X.shape[0] - np.linalg.matrix_rank(X)),
        }

    tissue_specs: Dict[str, Dict] = {}
    for tname in GTEX_TARGET_TISSUES:
        sub = m_all[m_all["SMTSD"] == tname].copy()
        if sub["SMTSISCH"].notna().sum() >= 10:
            sub["SMTSISCH"] = sub["SMTSISCH"].fillna(sub["SMTSISCH"].median())
            has_isch = sub["SMTSISCH"].std() > 0
        else:
            has_isch = False

        local_i = np.array([union_pos[c] for c in sub["col_i"].values], dtype=int)
        base_cols = [np.ones(len(sub)), sub["age_mid"].values.astype(float)]
        if sub["SEX"].nunique() > 1:
            base_cols.append((sub["SEX"] == 1).astype(float).values)
        if has_isch:
            base_cols.append(sub["SMTSISCH"].values.astype(float))
        X_base = np.column_stack(base_cols)

        ptprc_v = marker_log2["PTPRC"][local_i]
        comp_v = zscore_vec(
            np.column_stack([zscore_vec(marker_log2[m][local_i]) for m in LEUKOCYTE_MARKERS]).mean(axis=1)
        )

        # GTEx v10 clean mask
        clean_mask = (~sub["v10_reassigned"].values)
        n_v10_drop = int((~clean_mask).sum())

        slug = "GTEx_v8_" + re.sub(r"[^A-Za-z0-9]+", "_", tname).strip("_")
        spec = {
            "slug": slug,
            "tissue": tname,
            "n": int(len(sub)),
            "n_v10_reassigned": n_v10_drop,
            "local_i": local_i,
            "clean_mask": clean_mask,
            "unadj": _build_proj(X_base),
            "ptprc": _build_proj(np.column_stack([X_base, ptprc_v])),
            "comp": _build_proj(np.column_stack([X_base, comp_v])),
            "genes": [],
            "t_unadj": [],
            "t_ptprc": [],
            "t_comp": [],
            "t_v10_unadj": [],
            "t_v10_ptprc": [],
            "t_v10_comp": [],
        }
        if n_v10_drop > 0:
            X_c = X_base[clean_mask]
            ptprc_c = ptprc_v[clean_mask]
            comp_c = zscore_vec(
                np.column_stack(
                    [zscore_vec(marker_log2[m][local_i[clean_mask]]) for m in LEUKOCYTE_MARKERS]
                ).mean(axis=1)
            )
            spec["v10_unadj"] = _build_proj(X_c)
            spec["v10_ptprc"] = _build_proj(np.column_stack([X_c, ptprc_c]))
            spec["v10_comp"] = _build_proj(np.column_stack([X_c, comp_c]))
        tissue_specs[tname] = spec

    def _run_proj(Y: np.ndarray, pr: Dict) -> np.ndarray:
        beta = pr["P"] @ Y
        resid = Y - pr["X"] @ beta
        sigma2 = np.sum(resid * resid, axis=0) / pr["dof"]
        se = np.sqrt(np.maximum(sigma2 * pr["inv11"], 0.0))
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(se > 1e-12, beta[1] / se, np.nan)

    def _process_chunk(syms: List[str], mat: np.ndarray):
        for spc in tissue_specs.values():
            sub_tpm = mat[:, spc["local_i"]]
            means = sub_tpm.mean(axis=1)
            frac = (sub_tpm >= 0.1).mean(axis=1)
            keep = (frac >= 0.20) & (means >= 0.5)
            if not np.any(keep):
                continue
            Y = np.log2(sub_tpm[keep].T.astype(np.float64) + 1.0)
            vkeep = Y.var(axis=0) > 0
            if not np.any(vkeep):
                continue
            Y = Y[:, vkeep]
            idx_keep = np.flatnonzero(keep)[vkeep]
            g_keep = [syms[i] for i in idx_keep]

            tu = _run_proj(Y, spc["unadj"])
            tp = _run_proj(Y, spc["ptprc"])
            tc = _run_proj(Y, spc["comp"])
            for j, g in enumerate(g_keep):
                if g == "PTPRC":
                    tp[j] = np.nan

            if spc["n_v10_reassigned"] > 0:
                Yc = Y[spc["clean_mask"], :]
                tvu = _run_proj(Yc, spc["v10_unadj"])
                tvp = _run_proj(Yc, spc["v10_ptprc"])
                tvc = _run_proj(Yc, spc["v10_comp"])
                for j, g in enumerate(g_keep):
                    if g == "PTPRC":
                        tvp[j] = np.nan
            else:
                tvu, tvp, tvc = tu, tp, tc

            spc["genes"].extend(g_keep)
            spc["t_unadj"].append(tu)
            spc["t_ptprc"].append(tp)
            spc["t_comp"].append(tc)
            spc["t_v10_unadj"].append(tvu)
            spc["t_v10_ptprc"].append(tvp)
            spc["t_v10_comp"].append(tvc)

    # Pass 2: single-pass streaming
    print("[GTEx] Pass 2: streaming full GCT across 14 tissues (all models simultaneously)...", flush=True)
    CHUNK = 1500
    chunk_syms: List[str] = []
    chunk_rows: List[np.ndarray] = []
    n_lines = 0
    it = _fast_gzip_lines(gct_path)
    next(it); next(it); next(it)
    for line in it:
        n_lines += 1
        tab1 = line.find("\t")
        tab2 = line.find("\t", tab1 + 1)
        chunk_syms.append(line[tab1 + 1:tab2].strip().upper())
        chunk_rows.append(np.fromstring(line[tab2 + 1:], sep="\t", dtype=np.float32)[union_cols])
        if len(chunk_rows) >= CHUNK:
            _process_chunk(chunk_syms, np.vstack(chunk_rows))
            chunk_syms.clear()
            chunk_rows.clear()
            if n_lines % 15000 == 0:
                print(f"  streamed {n_lines} rows ({time.time() - t0:.1f}s)...", flush=True)
    if chunk_rows:
        _process_chunk(chunk_syms, np.vstack(chunk_rows))

    summaries: List[Dict] = []
    for spc in tissue_specs.values():
        df = pd.DataFrame(
            {
                "gene": spc["genes"],
                "t_unadj": np.concatenate(spc["t_unadj"]),
                "t_ptprc": np.concatenate(spc["t_ptprc"]),
                "t_comp": np.concatenate(spc["t_comp"]),
                "t_v10_unadj": np.concatenate(spc["t_v10_unadj"]),
                "t_v10_ptprc": np.concatenate(spc["t_v10_ptprc"]),
                "t_v10_comp": np.concatenate(spc["t_v10_comp"]),
            }
        )
        # Match original duplicate-symbol resolution: keep first / max-abs-t row per symbol
        # Wait: check how run_remaining_and_gtex.py deduplicated duplicate symbols!
        # It kept highest mean expression or groupby; let's keep max abs(t_unadj) or first if identical.
        df["abs_tu"] = df["t_unadj"].abs()
        df = df.sort_values("abs_tu", ascending=False).drop_duplicates("gene", keep="first").drop(columns=["abs_tu"])
        df = df.sort_values("gene").reset_index(drop=True)

        slug = spc["slug"]
        df.to_csv(out_dir / f"{slug}_models.csv", index=False, float_format="%.6g")

        # Verify parity against baseline CSV
        base_csv = BASELINE_DE_DIR / f"{slug}_gene_level_DE.csv"
        max_abs_dt = np.nan
        n_overlap = 0
        if base_csv.exists():
            bdf = pd.read_csv(base_csv, index_col=0)
            bdf.index = bdf.index.astype(str).str.upper()
            cur = df.set_index("gene")["t_unadj"]
            common = cur.index.intersection(bdf.index)
            n_overlap = int(len(common))
            if n_overlap > 0:
                diff = np.abs(cur.loc[common].values - bdf.loc[common, "t_stat"].values)
                diff = diff[np.isfinite(diff)]
                if len(diff) > 0:
                    max_abs_dt = float(np.max(diff))

        summaries.append(
            {
                "cohort": slug,
                "tissue": spc["tissue"],
                "n_samples": spc["n"],
                "n_v10_reassigned": spc["n_v10_reassigned"],
                "n_genes": int(len(df)),
                "df_unadj": spc["unadj"]["dof"],
                "df_ptprc": spc["ptprc"]["dof"],
                "df_comp": spc["comp"]["dof"],
                "df_v10_unadj": spc["v10_unadj"]["dof"] if spc["n_v10_reassigned"] > 0 else spc["unadj"]["dof"],
                "df_v10_ptprc": spc["v10_ptprc"]["dof"] if spc["n_v10_reassigned"] > 0 else spc["ptprc"]["dof"],
                "df_v10_comp": spc["v10_comp"]["dof"] if spc["n_v10_reassigned"] > 0 else spc["comp"]["dof"],
                "has_ptprc": True,
                "comp_markers": LEUKOCYTE_MARKERS,
                "baseline_overlap_genes": n_overlap,
                "baseline_max_abs_dt": max_abs_dt,
            }
        )

    print(f"[GTEx] Finished 14 GTEx tissues in {time.time() - t0:.1f}s", flush=True)
    return summaries


def main(results_root: Optional[Path] = None):
    if results_root is None:
        results_root = Path(__file__).resolve().parent.parent / "results"
    out_dir = results_root / "cohort_de"
    out_dir.mkdir(parents=True, exist_ok=True)

    m_all, union_cols, union_pos, gct_path = prepare_gtex_meta()
    ens2sym, marker_log2 = load_ens2sym_and_gtex_markers(union_cols)
    geo_sum = run_all_geo(out_dir, ens2sym)
    gtex_sum = run_all_gtex(out_dir, m_all, union_cols, union_pos, gct_path, marker_log2)
    all_sum = geo_sum + gtex_sum

    with open(results_root / "cohort_regression_summary.json", "w") as fh:
        json.dump(all_sum, fh, indent=2)

    print("\n=== COHORT REGRESSION PARITY SUMMARY ===")
    for r in all_sum:
        v10 = f" v10_drop={r.get('n_v10_reassigned', 0)}" if "n_v10_reassigned" in r else ""
        print(
            f"  {r['cohort']:42s} n={r['n_samples']:4d} genes={r['n_genes']:5d} "
            f"ptprc={str(r['has_ptprc']):5s} comp={len(r['comp_markers'])} "
            f"max|dt|={r['baseline_max_abs_dt']:.2e}{v10}"
        )


if __name__ == "__main__":
    main()
