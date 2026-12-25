#!/usr/bin/env python3
"""
Host-defense pathway rank-enrichment, 1,000-permutation FDR, leukocyte-infiltration
attenuation, leave-one-tissue-out (LOTO) / leave-one-cohort-out (LOCO) stability,
marker-excluded sensitivity, and gene-level directional decomposition.

Author: Jacob J. Rasmussen (Independent Researcher, Wisconsin, USA; ORCID: 0009-0009-7084-6523)
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

import numpy as np
import pandas as pd
from scipy import stats

from src.meta_analysis import (
    COHORT_META,
    bh_fdr,
    dl_pool_matrix,
    load_cohort_matrices,
)

GENESET_DIR = Path("/workspace/sim-audit/pan-tissue/genesets")
LEUKOCYTE_MARKERS = {"PTPRC", "S100A8", "S100A9", "LYZ"}

HOST_DEFENSE_PANEL: List[Dict] = [
    # Family A: Interferon & Cytokine Inflammation
    {"family": "A_Interferon_Inflammation", "short": "IFN-gamma Response", "library": "MSigDB_Hallmark_2020", "gmt": "MSigDB_Hallmark_2020.gmt", "term": "Interferon Gamma Response"},
    {"family": "A_Interferon_Inflammation", "short": "IFN-alpha Response", "library": "MSigDB_Hallmark_2020", "gmt": "MSigDB_Hallmark_2020.gmt", "term": "Interferon Alpha Response"},
    {"family": "A_Interferon_Inflammation", "short": "Inflammatory Response", "library": "MSigDB_Hallmark_2020", "gmt": "MSigDB_Hallmark_2020.gmt", "term": "Inflammatory Response"},
    {"family": "A_Interferon_Inflammation", "short": "IL-6/JAK/STAT3 Signaling", "library": "MSigDB_Hallmark_2020", "gmt": "MSigDB_Hallmark_2020.gmt", "term": "IL-6/JAK/STAT3 Signaling"},
    # Family B: Complement & Antimicrobial Humoral/Peptide Effectors
    {"family": "B_Complement_Antimicrobial", "short": "Complement", "library": "MSigDB_Hallmark_2020", "gmt": "MSigDB_Hallmark_2020.gmt", "term": "Complement"},
    {"family": "B_Complement_Antimicrobial", "short": "Defense Resp. to Bacterium", "library": "GO_Biological_Process_2023", "gmt": "GO_Biological_Process_2023.gmt", "term": "Defense Response To Bacterium (GO:0042742)"},
    {"family": "B_Complement_Antimicrobial", "short": "Antimicrobial Humoral Resp.", "library": "GO_Biological_Process_2023", "gmt": "GO_Biological_Process_2023.gmt", "term": "Antimicrobial Humoral Response (GO:0019730)"},
    {"family": "B_Complement_Antimicrobial", "short": "Antimicrobial Peptides", "library": "Reactome_2022", "gmt": "Reactome_2022.gmt", "term": "Antimicrobial Peptides R-HSA-6803157"},
    # Family C: Myeloid / Pathogen-Sensing / Split Programs
    {"family": "C_Myeloid_Sensing_Split", "short": "Innate Immune System", "library": "Reactome_2022", "gmt": "Reactome_2022.gmt", "term": "Innate Immune System R-HSA-168249"},
    {"family": "C_Myeloid_Sensing_Split", "short": "Neutrophil Degranulation", "library": "Reactome_2022", "gmt": "Reactome_2022.gmt", "term": "Neutrophil Degranulation R-HSA-6798695"},
    {"family": "C_Myeloid_Sensing_Split", "short": "Inflammasomes", "library": "Reactome_2022", "gmt": "Reactome_2022.gmt", "term": "Inflammasomes R-HSA-622312"},
    {"family": "C_Myeloid_Sensing_Split", "short": "NLR Signaling Pathways", "library": "Reactome_2022", "gmt": "Reactome_2022.gmt", "term": "Nucleotide-binding Domain, Leucine Rich Repeat Containing NLR Signaling Pathways R-HSA-168643"},
    {"family": "C_Myeloid_Sensing_Split", "short": "Toll-like Receptor Cascades", "library": "Reactome_2022", "gmt": "Reactome_2022.gmt", "term": "Toll-like Receptor Cascades R-HSA-168898"},
    {"family": "C_Myeloid_Sensing_Split", "short": "Defensins", "library": "Reactome_2022", "gmt": "Reactome_2022.gmt", "term": "Defensins R-HSA-1461973"},
]


def load_panel_genesets() -> Dict[str, Set[str]]:
    by_file: Dict[str, Set[str]] = {}
    for p in HOST_DEFENSE_PANEL:
        by_file.setdefault(p["gmt"], set()).add(p["term"])

    out: Dict[str, Set[str]] = {}
    for gmt_fn, wanted in by_file.items():
        with open(GENESET_DIR / gmt_fn, encoding="utf-8") as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if parts[0] in wanted:
                    out[parts[0]] = {g.strip().upper() for g in parts[2:] if g.strip()}
    missing = [p["term"] for p in HOST_DEFENSE_PANEL if p["term"] not in out]
    if missing:
        raise ValueError(f"Missing GMT terms: {missing}")
    return out


def mann_whitney_rank_z(scores: pd.Series, members: Set[str]) -> Tuple[float, float, int]:
    """Two-sided normal-approximation Mann-Whitney U rank-z (positive = enriched at top)."""
    s = scores.dropna()
    n = len(s)
    in_mask = s.index.isin(members)
    n1 = int(in_mask.sum())
    n0 = n - n1
    if n1 < 3 or n0 < 3:
        return np.nan, np.nan, n1
    ranks = stats.rankdata(s.values, method="average")
    r1 = ranks[in_mask].sum()
    u1 = r1 - n1 * (n1 + 1) / 2.0
    mu = n1 * n0 / 2.0
    # Tie-corrected variance
    _, counts = np.unique(ranks, return_counts=True)
    tie_corr = np.sum(counts ** 3 - counts) / (n * (n - 1)) if n > 1 else 0.0
    var = (n1 * n0 / 12.0) * ((n + 1) - tie_corr)
    if var <= 0:
        return np.nan, np.nan, n1
    z = (u1 - mu) / np.sqrt(var)
    p = float(2.0 * stats.norm.sf(abs(z)))
    return float(z), p, n1


def permutation_pvalues(
    scores: pd.Series,
    panel_sets: Dict[str, Set[str]],
    n_perm: int = 1000,
    seed: int = 20261225,
) -> Dict[str, Tuple[float, float]]:
    """Fast vectorized 1,000 gene-label permutation test for Mann-Whitney rank-z."""
    s = scores.dropna()
    n = len(s)
    ranks = stats.rankdata(s.values, method="average")
    _, counts = np.unique(ranks, return_counts=True)
    tie_corr = np.sum(counts ** 3 - counts) / (n * (n - 1)) if n > 1 else 0.0
    gene_idx = {g: i for i, g in enumerate(s.index)}

    rng = np.random.default_rng(seed)
    # Pre-generate n_perm random permutations of ranks (shape: n_perm x n)
    # Even faster: for each unique set size n1, draw n_perm random subsets via argsort or choice
    # Actually permuting the rank vector once per perm is O(n_perm * n) ~ 20M ops -> ~0.3s in numpy!
    obs_z: Dict[str, float] = {}
    term_indices: Dict[str, np.ndarray] = {}
    term_mu_sd: Dict[str, Tuple[float, float]] = {}

    for term, members in panel_sets.items():
        idx = np.array([gene_idx[g] for g in members if g in gene_idx], dtype=int)
        n1 = len(idx)
        n0 = n - n1
        if n1 < 3 or n0 < 3:
            obs_z[term] = np.nan
            continue
        mu = n1 * n0 / 2.0
        sd = np.sqrt((n1 * n0 / 12.0) * ((n + 1) - tie_corr))
        u_obs = ranks[idx].sum() - n1 * (n1 + 1) / 2.0
        obs_z[term] = float((u_obs - mu) / sd)
        term_indices[term] = idx
        term_mu_sd[term] = (mu, sd)

    exceed = {term: 0 for term in term_indices}
    perm_ranks = ranks.copy()
    for _ in range(n_perm):
        rng.shuffle(perm_ranks)
        for term, idx in term_indices.items():
            n1 = len(idx)
            mu, sd = term_mu_sd[term]
            u_p = perm_ranks[idx].sum() - n1 * (n1 + 1) / 2.0
            z_p = (u_p - mu) / sd
            if abs(z_p) >= abs(obs_z[term]):
                exceed[term] += 1

    out: Dict[str, Tuple[float, float]] = {}
    for term in panel_sets:
        if term in exceed:
            p_perm = (exceed[term] + 1.0) / (n_perm + 1.0)
            out[term] = (obs_z[term], float(p_perm))
        else:
            out[term] = (np.nan, np.nan)
    return out


def attenuation_pct(z_unadj: float, z_adj: float) -> float:
    """Percent attenuation of positive/signed rank-z: 100 * (1 - z_adj / z_unadj) when |z_unadj| >= 1.5."""
    if not (np.isfinite(z_unadj) and np.isfinite(z_adj)) or abs(z_unadj) < 1e-6:
        return np.nan
    return float(100.0 * (z_unadj - z_adj) / z_unadj)


def run_pathway_audit(results_root: Optional[Path] = None) -> Dict:
    if results_root is None:
        results_root = Path(__file__).resolve().parent.parent / "results"
    meta_dir = results_root / "meta"
    panel_sets = load_panel_genesets()

    # 1. Primary 28-solid-organ attenuation table (Table 1) + 1,000 permutations + marker-excluded sensitivity + GTEx v10 check
    solid_df = pd.read_csv(meta_dir / "meta_solid28.csv").set_index("gene")
    all31_df = pd.read_csv(meta_dir / "meta_all31.csv").set_index("gene")
    blood3_df = pd.read_csv(meta_dir / "meta_blood3.csv").set_index("gene")

    perm_unadj = permutation_pvalues(solid_df["unadj_meta_z"], panel_sets, n_perm=1000, seed=20261225)
    perm_ptprc = permutation_pvalues(solid_df["ptprc_meta_z"], panel_sets, n_perm=1000, seed=20261226)
    perm_comp = permutation_pvalues(solid_df["comp_meta_z"], panel_sets, n_perm=1000, seed=20261227)

    # Marker-excluded sensitivity (remove PTPRC, S100A8, S100A9, LYZ from pathway sets)
    panel_nomark = {t: (m - LEUKOCYTE_MARKERS) for t, m in panel_sets.items()}

    rows = []
    for p in HOST_DEFENSE_PANEL:
        term = p["term"]
        members = panel_sets[term]
        zu, pu_asy, n_in = mann_whitney_rank_z(solid_df["unadj_meta_z"], members)
        zp, pp_asy, _ = mann_whitney_rank_z(solid_df["ptprc_meta_z"], members)
        zc, pc_asy, _ = mann_whitney_rank_z(solid_df["comp_meta_z"], members)

        # Marker-excluded sensitivity
        zp_nm, _, _ = mann_whitney_rank_z(solid_df["ptprc_meta_z"], panel_nomark[term])
        zc_nm, _, _ = mann_whitney_rank_z(solid_df["comp_meta_z"], panel_nomark[term])

        # GTEx v10 clean sensitivity on solid28
        zu_v10, _, _ = mann_whitney_rank_z(solid_df["v10_unadj_meta_z"], members)
        zp_v10, _, _ = mann_whitney_rank_z(solid_df["v10_ptprc_meta_z"], members)
        zc_v10, _, _ = mann_whitney_rank_z(solid_df["v10_comp_meta_z"], members)

        # All-31 and blood-3 for contrast
        zu_31, _, _ = mann_whitney_rank_z(all31_df["unadj_meta_z"], members)
        zp_31, _, _ = mann_whitney_rank_z(all31_df["ptprc_meta_z"], members)
        zc_31, _, _ = mann_whitney_rank_z(all31_df["comp_meta_z"], members)
        zu_bl, _, _ = mann_whitney_rank_z(blood3_df["unadj_meta_z"], members)
        zp_bl, _, _ = mann_whitney_rank_z(blood3_df["ptprc_meta_z"], members)

        # Gene-level directional counts in solid28 (unadj vs ptprc-adj at q <= 0.05)
        sub_g = solid_df.loc[solid_df.index.isin(members)]
        sig_u_up = int(((sub_g["unadj_q_bh"] <= 0.05) & (sub_g["unadj_meta_z"] > 0)).sum())
        sig_u_dn = int(((sub_g["unadj_q_bh"] <= 0.05) & (sub_g["unadj_meta_z"] < 0)).sum())
        sig_p_up = int(((sub_g["ptprc_q_bh"] <= 0.05) & (sub_g["ptprc_meta_z"] > 0)).sum())
        sig_p_dn = int(((sub_g["ptprc_q_bh"] <= 0.05) & (sub_g["ptprc_meta_z"] < 0)).sum())
        sig_c_up = int(((sub_g["comp_q_bh"] <= 0.05) & (sub_g["comp_meta_z"] > 0)).sum())
        sig_c_dn = int(((sub_g["comp_q_bh"] <= 0.05) & (sub_g["comp_meta_z"] < 0)).sum())

        rows.append(
            {
                "family": p["family"],
                "pathway": p["short"],
                "library": p["library"],
                "term": term,
                "n_genes_in_universe": n_in,
                "solid28_unadj_z": zu,
                "solid28_unadj_perm_p": perm_unadj[term][1],
                "solid28_ptprc_z": zp,
                "solid28_ptprc_perm_p": perm_ptprc[term][1],
                "solid28_ptprc_atten_pct": attenuation_pct(zu, zp),
                "solid28_comp_z": zc,
                "solid28_comp_perm_p": perm_comp[term][1],
                "solid28_comp_atten_pct": attenuation_pct(zu, zc),
                "solid28_ptprc_nomark_z": zp_nm,
                "solid28_comp_nomark_z": zc_nm,
                "solid28_v10_unadj_z": zu_v10,
                "solid28_v10_ptprc_z": zp_v10,
                "solid28_v10_comp_z": zc_v10,
                "all31_unadj_z": zu_31,
                "all31_ptprc_z": zp_31,
                "all31_comp_z": zc_31,
                "blood3_unadj_z": zu_bl,
                "blood3_ptprc_z": zp_bl,
                "sig_unadj_up": sig_u_up,
                "sig_unadj_down": sig_u_dn,
                "sig_ptprc_up": sig_p_up,
                "sig_ptprc_down": sig_p_dn,
                "sig_comp_up": sig_c_up,
                "sig_comp_down": sig_c_dn,
            }
        )

    t1 = pd.DataFrame(rows)
    t1["solid28_unadj_perm_q"] = bh_fdr(t1["solid28_unadj_perm_p"].values)
    t1["solid28_ptprc_perm_q"] = bh_fdr(t1["solid28_ptprc_perm_p"].values)
    t1["solid28_comp_perm_q"] = bh_fdr(t1["solid28_comp_perm_p"].values)

    # 2. Platform & Matched-Tissue GEO vs GTEx strata (Table 2)
    strata_list = [
        "solid28",
        "geo_solid15",
        "gtex_solid13",
        "geo_microarray12",
        "geo_rnaseq5",
        "gtex14",
        "matched_solid_GEO",
        "matched_solid_GTEx",
        "matched_GEO_Skin",
        "matched_GTEx_Skin",
        "matched_GEO_Liver",
        "matched_GTEx_Liver",
        "matched_GEO_Brain",
        "matched_GTEx_Brain",
        "matched_GEO_Heart_LV",
        "matched_GTEx_Heart_LV",
        "matched_GEO_Lung",
        "matched_GTEx_Lung",
        "matched_GEO_Adipose",
        "matched_GTEx_Adipose",
        "matched_GEO_Muscle",
        "matched_GTEx_Muscle",
        "matched_GEO_Blood",
        "matched_GTEx_Blood",
    ]
    strata_rows = []
    for sname in strata_list:
        sdf = pd.read_csv(meta_dir / f"meta_{sname}.csv").set_index("gene")
        for p in HOST_DEFENSE_PANEL:
            term = p["term"]
            members = panel_sets[term]
            zu, _, n_in = mann_whitney_rank_z(sdf["unadj_meta_z"], members)
            zp, _, _ = mann_whitney_rank_z(sdf["ptprc_meta_z"], members)
            zc, _, _ = mann_whitney_rank_z(sdf["comp_meta_z"], members)
            strata_rows.append(
                {
                    "stratum": sname,
                    "family": p["family"],
                    "pathway": p["short"],
                    "n_genes": n_in,
                    "unadj_z": zu,
                    "ptprc_z": zp,
                    "comp_z": zc,
                    "ptprc_atten_pct": attenuation_pct(zu, zp),
                    "comp_atten_pct": attenuation_pct(zu, zc),
                }
            )
    t2 = pd.DataFrame(strata_rows)
    t2.to_csv(results_root / "table2_cohort_tissue_strata.csv", index=False, float_format="%.4f")

    # 3. Leave-One-Tissue-Out (LOTO) & Leave-One-Cohort-Out (LOCO) stability on solid28
    genes, mats, cmeta = load_cohort_matrices(results_root)
    solid_idx = [i for i, c in enumerate(cmeta) if not c["is_blood"]]
    solid_tissues = sorted({cmeta[i]["tissue_group"] for i in solid_idx})

    loto_rows = []
    for tg in solid_tissues:
        keep_idx = [i for i in solid_idx if cmeta[i]["tissue_group"] != tg]
        for m in ("unadj", "ptprc", "comp"):
            Z, V = mats[m]
            res = dl_pool_matrix(Z[:, keep_idx], V[keep_idx], min_k=8)
            s_z = pd.Series(res["meta_z"], index=genes)
            for p in HOST_DEFENSE_PANEL:
                zv, _, _ = mann_whitney_rank_z(s_z, panel_sets[p["term"]])
                loto_rows.append({"left_out_tissue": tg, "model": m, "pathway": p["short"], "rank_z": zv})
    loto_df = pd.DataFrame(loto_rows)
    loto_df.to_csv(results_root / "loto_stability_solid28.csv", index=False, float_format="%.4f")

    loco_rows = []
    for drop_i in solid_idx:
        keep_idx = [i for i in solid_idx if i != drop_i]
        for m in ("unadj", "ptprc", "comp"):
            Z, V = mats[m]
            res = dl_pool_matrix(Z[:, keep_idx], V[keep_idx], min_k=9)
            s_z = pd.Series(res["meta_z"], index=genes)
            for p in HOST_DEFENSE_PANEL:
                zv, _, _ = mann_whitney_rank_z(s_z, panel_sets[p["term"]])
                loco_rows.append(
                    {"left_out_cohort": cmeta[drop_i]["cohort"], "model": m, "pathway": p["short"], "rank_z": zv}
                )
    loco_df = pd.DataFrame(loco_rows)
    loco_df.to_csv(results_root / "loco_stability_solid28.csv", index=False, float_format="%.4f")

    # Add LOTO min/max for ptprc_z and comp_z to Table 1
    loto_p = loto_df[loto_df["model"] == "ptprc"].groupby("pathway")["rank_z"].agg(["min", "max"])
    loto_c = loto_df[loto_df["model"] == "comp"].groupby("pathway")["rank_z"].agg(["min", "max"])
    t1["loto_ptprc_min_z"] = t1["pathway"].map(loto_p["min"])
    t1["loto_ptprc_max_z"] = t1["pathway"].map(loto_p["max"])
    t1["loto_comp_min_z"] = t1["pathway"].map(loto_c["min"])
    t1["loto_comp_max_z"] = t1["pathway"].map(loto_c["max"])

    t1.to_csv(results_root / "table1_pathway_attenuation.csv", index=False, float_format="%.4f")

    # 4. Gene-level decomposition CSV for key pathways (IFN-gamma, Antimicrobial Humoral, Neutrophil Degranulation, Complement)
    decomp_rows = []
    for short_name in ("IFN-gamma Response", "Antimicrobial Humoral Resp.", "Neutrophil Degranulation", "Complement"):
        p = next(x for x in HOST_DEFENSE_PANEL if x["short"] == short_name)
        sub = solid_df.loc[solid_df.index.isin(panel_sets[p["term"]])].copy()
        sub["pathway"] = short_name
        sub["gene"] = sub.index
        sub["delta_z_ptprc"] = sub["ptprc_meta_z"] - sub["unadj_meta_z"]
        sub["delta_z_comp"] = sub["comp_meta_z"] - sub["unadj_meta_z"]
        decomp_rows.append(
            sub[
                [
                    "pathway",
                    "gene",
                    "unadj_meta_z",
                    "unadj_q_bh",
                    "ptprc_meta_z",
                    "ptprc_q_bh",
                    "comp_meta_z",
                    "comp_q_bh",
                    "unadj_I2_pct",
                    "delta_z_ptprc",
                    "delta_z_comp",
                ]
            ]
        )
    decomp_df = pd.concat(decomp_rows, ignore_index=True)
    decomp_df.to_csv(results_root / "gene_level_decomposition.csv", index=False, float_format="%.4f")

    print("\n=== TABLE 1: SOLID-28 HOST-DEFENSE ATTENUATION ===")
    cols_show = [
        "pathway",
        "solid28_unadj_z",
        "solid28_ptprc_z",
        "solid28_ptprc_atten_pct",
        "solid28_ptprc_perm_q",
        "solid28_comp_z",
        "solid28_comp_atten_pct",
        "solid28_comp_perm_q",
    ]
    print(t1[cols_show].to_string(index=False))
    return {"table1": t1, "table2": t2, "loto": loto_df, "loco": loco_df}


if __name__ == "__main__":
    run_pathway_audit()
