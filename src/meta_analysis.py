#!/usr/bin/env python3
"""
DerSimonian-Laird random-effects meta-analysis across all 31 cohorts and strata
for Unadjusted, PTPRC-Adjusted, Composite-ImmuneIndex-Adjusted, and GTEx-v10-clean models.

Author: Jacob J. Rasmussen (Independent Researcher, Wisconsin, USA; ORCID: 0009-0009-7084-6523)
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from scipy import stats

COHORT_META: List[Dict] = [
    {"cohort": "GSE106940", "source": "GEO", "platform_class": "GEO_microarray", "tissue_group": "Skin", "is_blood": False},
    {"cohort": "GSE107037", "source": "GEO", "platform_class": "GEO_microarray", "tissue_group": "Liver", "is_blood": False},
    {"cohort": "GSE11882_individual_level", "source": "GEO", "platform_class": "GEO_microarray", "tissue_group": "Brain", "is_blood": False},
    {"cohort": "GSE133815", "source": "GEO", "platform_class": "GEO_microarray", "tissue_group": "Liver", "is_blood": False},
    {"cohort": "GSE152738", "source": "GEO", "platform_class": "GEO_microarray", "tissue_group": "Liver", "is_blood": False},
    {"cohort": "GSE165192", "source": "GEO", "platform_class": "GEO_RNAseq", "tissue_group": "Lung", "is_blood": False},
    {"cohort": "GSE175495", "source": "GEO", "platform_class": "GEO_RNAseq", "tissue_group": "Adipose", "is_blood": False},
    {"cohort": "GSE18876", "source": "GEO", "platform_class": "GEO_microarray", "tissue_group": "Skin", "is_blood": False},
    {"cohort": "GSE214476", "source": "GEO", "platform_class": "GEO_RNAseq", "tissue_group": "Endothelial", "is_blood": False},
    {"cohort": "GSE237029", "source": "GEO", "platform_class": "GEO_microarray", "tissue_group": "Blood", "is_blood": True},
    {"cohort": "GSE263566", "source": "GEO", "platform_class": "GEO_RNAseq", "tissue_group": "Heart_LV", "is_blood": False},
    {"cohort": "GSE293163", "source": "GEO", "platform_class": "GEO_RNAseq", "tissue_group": "Blood", "is_blood": True},
    {"cohort": "GSE32719", "source": "GEO", "platform_class": "GEO_microarray", "tissue_group": "BoneMarrow_HSC", "is_blood": False},
    {"cohort": "GSE38718", "source": "GEO", "platform_class": "GEO_microarray", "tissue_group": "Muscle", "is_blood": False},
    {"cohort": "GSE53890", "source": "GEO", "platform_class": "GEO_microarray", "tissue_group": "Brain", "is_blood": False},
    {"cohort": "GSE67098", "source": "GEO", "platform_class": "GEO_microarray", "tissue_group": "Skin", "is_blood": False},
    {"cohort": "GSE96750_age_ge18", "source": "GEO", "platform_class": "GEO_microarray", "tissue_group": "Heart_LV", "is_blood": False},
    {"cohort": "GTEx_v8_Adipose_Subcutaneous", "source": "GTEx", "platform_class": "GTEx_RNAseq", "tissue_group": "Adipose", "is_blood": False},
    {"cohort": "GTEx_v8_Artery_Aorta", "source": "GTEx", "platform_class": "GTEx_RNAseq", "tissue_group": "Artery", "is_blood": False},
    {"cohort": "GTEx_v8_Artery_Tibial", "source": "GTEx", "platform_class": "GTEx_RNAseq", "tissue_group": "Artery", "is_blood": False},
    {"cohort": "GTEx_v8_Brain_Cortex", "source": "GTEx", "platform_class": "GTEx_RNAseq", "tissue_group": "Brain", "is_blood": False},
    {"cohort": "GTEx_v8_Brain_Frontal_Cortex_BA9", "source": "GTEx", "platform_class": "GTEx_RNAseq", "tissue_group": "Brain", "is_blood": False},
    {"cohort": "GTEx_v8_Brain_Hippocampus", "source": "GTEx", "platform_class": "GTEx_RNAseq", "tissue_group": "Brain", "is_blood": False},
    {"cohort": "GTEx_v8_Heart_Left_Ventricle", "source": "GTEx", "platform_class": "GTEx_RNAseq", "tissue_group": "Heart_LV", "is_blood": False},
    {"cohort": "GTEx_v8_Kidney_Cortex", "source": "GTEx", "platform_class": "GTEx_RNAseq", "tissue_group": "Kidney", "is_blood": False},
    {"cohort": "GTEx_v8_Liver", "source": "GTEx", "platform_class": "GTEx_RNAseq", "tissue_group": "Liver", "is_blood": False},
    {"cohort": "GTEx_v8_Lung", "source": "GTEx", "platform_class": "GTEx_RNAseq", "tissue_group": "Lung", "is_blood": False},
    {"cohort": "GTEx_v8_Muscle_Skeletal", "source": "GTEx", "platform_class": "GTEx_RNAseq", "tissue_group": "Muscle", "is_blood": False},
    {"cohort": "GTEx_v8_Skin_Not_Sun_Exposed_Suprapubic", "source": "GTEx", "platform_class": "GTEx_RNAseq", "tissue_group": "Skin", "is_blood": False},
    {"cohort": "GTEx_v8_Skin_Sun_Exposed_Lower_leg", "source": "GTEx", "platform_class": "GTEx_RNAseq", "tissue_group": "Skin", "is_blood": False},
    {"cohort": "GTEx_v8_Whole_Blood", "source": "GTEx", "platform_class": "GTEx_RNAseq", "tissue_group": "Blood", "is_blood": True},
]

ALIAS_MAP = {"CTGF": "CCN2"}


def bh_fdr(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, dtype=float)
    q = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    if not np.any(ok):
        return q
    pv = p[ok]
    n = len(pv)
    order = np.argsort(pv)
    ranked = pv[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(ranked, 0.0, 1.0)
    q[ok] = out
    return q


def t_to_fisher_z(t: np.ndarray, df: int) -> Tuple[np.ndarray, float]:
    """Convert OLS t-statistic to Fisher z of partial correlation and sampling variance."""
    t = np.asarray(t, dtype=np.float64)
    r = t / np.sqrt(t * t + float(df))
    r = np.clip(r, -0.999999, 0.999999)
    z = np.arctanh(r)
    v = 1.0 / max(float(df - 1), 1.0)
    return z, v


def dl_pool_matrix(Z: np.ndarray, V: np.ndarray, min_k: int = 10) -> Dict[str, np.ndarray]:
    """Vectorized DerSimonian-Laird random-effects meta-analysis across rows (genes).
    Z: (n_genes, n_cohorts) Fisher z (NaN where missing)
    V: (n_cohorts,) sampling variance per cohort
    """
    valid = np.isfinite(Z)
    k = valid.sum(axis=1)
    W = np.where(valid, 1.0 / V[None, :], 0.0)
    sum_w = W.sum(axis=1)
    sum_w2 = (W * W).sum(axis=1)
    Z0 = np.where(valid, Z, 0.0)

    with np.errstate(divide="ignore", invalid="ignore"):
        theta_fe = (W * Z0).sum(axis=1) / sum_w
        Q = (W * (Z0 - theta_fe[:, None]) ** 2 * valid).sum(axis=1)
        C = sum_w - sum_w2 / sum_w
        tau2 = np.where((k > 1) & (C > 0), np.maximum(0.0, (Q - (k - 1)) / C), 0.0)
        I2 = np.where((k > 1) & (Q > 0), np.maximum(0.0, (Q - (k - 1)) / Q) * 100.0, 0.0)

        W_re = np.where(valid, 1.0 / (V[None, :] + tau2[:, None]), 0.0)
        sum_w_re = W_re.sum(axis=1)
        theta_re = (W_re * Z0).sum(axis=1) / sum_w_re
        se_re = np.sqrt(1.0 / sum_w_re)
        meta_z = theta_re / se_re
        r_re = np.tanh(theta_re)
        p_meta = 2.0 * stats.norm.sf(np.abs(meta_z))

    keep = k >= min_k
    for arr in (theta_re, r_re, se_re, meta_z, p_meta, Q, tau2, I2):
        arr[~keep] = np.nan
    q_bh = bh_fdr(p_meta)
    return {
        "k": k,
        "theta_re": theta_re,
        "r_re": r_re,
        "se_re": se_re,
        "meta_z": meta_z,
        "p_meta": p_meta,
        "q_bh": q_bh,
        "Q": Q,
        "tau2": tau2,
        "I2_pct": I2,
    }


def load_cohort_matrices(
    results_root: Path,
) -> Tuple[List[str], Dict[str, Tuple[np.ndarray, np.ndarray]], List[Dict]]:
    """Load per-cohort model CSVs and build aligned (n_genes, 31) Fisher-z & variance arrays."""
    with open(results_root / "cohort_regression_summary.json") as fh:
        reg_sum = {r["cohort"]: r for r in json.load(fh)}

    cohort_dir = results_root / "cohort_de"
    per_cohort_dfs: Dict[str, pd.DataFrame] = {}
    gene_set = set()

    for cm in COHORT_META:
        c = cm["cohort"]
        df = pd.read_csv(cohort_dir / f"{c}_models.csv")
        df["gene"] = df["gene"].astype(str).str.upper().replace(ALIAS_MAP)
        df = df.groupby("gene", as_index=True).mean(numeric_only=True)
        per_cohort_dfs[c] = df
        gene_set.update(df.index.tolist())

    genes = sorted(gene_set)
    n_g = len(genes)
    n_c = len(COHORT_META)

    models = ["unadj", "ptprc", "comp", "v10_unadj", "v10_ptprc", "v10_comp"]
    mats: Dict[str, Tuple[np.ndarray, np.ndarray]] = {}

    for m in models:
        Z = np.full((n_g, n_c), np.nan, dtype=np.float64)
        V = np.full(n_c, np.nan, dtype=np.float64)
        for j, cm in enumerate(COHORT_META):
            c = cm["cohort"]
            r = reg_sum[c]
            df_c = per_cohort_dfs[c]
            if m.startswith("v10_"):
                base_m = m[4:]
                col = f"t_{m}" if f"t_{m}" in df_c.columns else f"t_{base_m}"
                dof = r.get(f"df_{m}", r[f"df_{base_m}"])
            else:
                col = f"t_{m}"
                dof = r[f"df_{m}"]
            if dof is None or dof <= 1:
                V[j] = 1.0
                continue
            aligned = df_c[col].reindex(genes).values
            zj, vj = t_to_fisher_z(aligned, int(dof))
            Z[:, j] = zj
            V[j] = vj
        mats[m] = (Z, V)

    return genes, mats, COHORT_META


def run_meta_analyses(results_root: Optional[Path] = None) -> Dict[str, pd.DataFrame]:
    if results_root is None:
        results_root = Path(__file__).resolve().parent.parent / "results"
    genes, mats, cmeta = load_cohort_matrices(results_root)

    strata = {
        "all31": (list(range(len(cmeta))), 10),
        "solid28": ([i for i, c in enumerate(cmeta) if not c["is_blood"]], 10),
        "blood3": ([i for i, c in enumerate(cmeta) if c["is_blood"]], 2),
        "geo17": ([i for i, c in enumerate(cmeta) if c["source"] == "GEO"], 5),
        "gtex14": ([i for i, c in enumerate(cmeta) if c["source"] == "GTEx"], 5),
        "geo_solid15": ([i for i, c in enumerate(cmeta) if c["source"] == "GEO" and not c["is_blood"]], 5),
        "gtex_solid13": ([i for i, c in enumerate(cmeta) if c["source"] == "GTEx" and not c["is_blood"]], 5),
        "geo_microarray12": ([i for i, c in enumerate(cmeta) if c["platform_class"] == "GEO_microarray"], 5),
        "geo_rnaseq5": ([i for i, c in enumerate(cmeta) if c["platform_class"] == "GEO_RNAseq"], 3),
    }

    # Matched tissues present in both GEO and GTEx
    matched_tissues = ["Skin", "Liver", "Brain", "Heart_LV", "Lung", "Adipose", "Muscle", "Blood"]
    for tg in matched_tissues:
        geo_idx = [i for i, c in enumerate(cmeta) if c["source"] == "GEO" and c["tissue_group"] == tg]
        gtex_idx = [i for i, c in enumerate(cmeta) if c["source"] == "GTEx" and c["tissue_group"] == tg]
        if geo_idx:
            strata[f"matched_GEO_{tg}"] = (geo_idx, 1)
        if gtex_idx:
            strata[f"matched_GTEx_{tg}"] = (gtex_idx, 1)

    # Also pooled matched-solid-organ GEO (13 cohorts in 7 matched solid tissues) vs matched-solid-organ GTEx (10 cohorts in 7 matched solid tissues)
    solid_matched = ["Skin", "Liver", "Brain", "Heart_LV", "Lung", "Adipose", "Muscle"]
    strata["matched_solid_GEO"] = (
        [i for i, c in enumerate(cmeta) if c["source"] == "GEO" and c["tissue_group"] in solid_matched],
        5,
    )
    strata["matched_solid_GTEx"] = (
        [i for i, c in enumerate(cmeta) if c["source"] == "GTEx" and c["tissue_group"] in solid_matched],
        5,
    )

    out_tables: Dict[str, pd.DataFrame] = {}
    for sname, (idxs, min_k) in strata.items():
        cols = {"gene": genes}
        for m in ("unadj", "ptprc", "comp"):
            Z, V = mats[m]
            res = dl_pool_matrix(Z[:, idxs], V[idxs], min_k=min_k)
            for key in ("k", "r_re", "meta_z", "p_meta", "q_bh", "I2_pct"):
                cols[f"{m}_{key}"] = res[key]
        if sname in ("all31", "solid28", "gtex14", "gtex_solid13"):
            for m in ("v10_unadj", "v10_ptprc", "v10_comp"):
                Z, V = mats[m]
                res = dl_pool_matrix(Z[:, idxs], V[idxs], min_k=min_k)
                cols[f"{m}_meta_z"] = res["meta_z"]
                cols[f"{m}_r_re"] = res["r_re"]
                cols[f"{m}_q_bh"] = res["q_bh"]

        df = pd.DataFrame(cols)
        # Keep genes that appear in at least one model
        keep = df["unadj_meta_z"].notna() | df["ptprc_meta_z"].notna() | df["comp_meta_z"].notna()
        df = df.loc[keep].reset_index(drop=True)
        out_tables[sname] = df

    # Save primary tables
    meta_dir = results_root / "meta"
    meta_dir.mkdir(parents=True, exist_ok=True)
    for sname, df in out_tables.items():
        df.to_csv(meta_dir / f"meta_{sname}.csv", index=False, float_format="%.6g")

    # Quick parity check on all31 unadj vs published pan_tissue_v10_meta_analysis.csv
    pub_path = Path("/workspace/polish-sweep/pan-tissue-aging-atlas/results/pan_tissue_v10_meta_analysis.csv")
    if pub_path.exists():
        pub = pd.read_csv(pub_path)
        pub["gene"] = pub["gene"].astype(str).str.upper()
        cur = out_tables["all31"].set_index("gene")
        pub_i = pub.set_index("gene")
        common = cur.index.intersection(pub_i.index)
        dz = np.abs(cur.loc[common, "unadj_meta_z"] - pub_i.loc[common, "meta_z"])
        print(
            f"[META PARITY] all31 unadj vs published v10 ({len(common)} genes): "
            f"median|dz|={float(dz.median()):.2e}, p99|dz|={float(dz.quantile(0.99)):.2e}, max|dz|={float(dz.max()):.2e}",
            flush=True,
        )

    return out_tables


if __name__ == "__main__":
    run_meta_analyses()
