#!/usr/bin/env python3
"""
Annotation/coverage QC control (203 GEO-vs-GTEx sign-flipping genes + protein-coding
multi-platform sensitivity) and 2025-2026 external benchmark cross-checks
(Tyshkovskiy et al., Nature 2026; Gong/Allen et al., Nature 2025; HCATA, Commun. Biol. 2025).

Author: Jacob J. Rasmussen (Independent Researcher, Wisconsin, USA; ORCID: 0009-0009-7084-6523)
"""
from __future__ import annotations

import gzip
import json
import re
from pathlib import Path
from typing import Dict, Optional

import numpy as np
import pandas as pd
from scipy import stats

from src.pathway_audit import HOST_DEFENSE_PANEL, attenuation_pct, load_panel_genesets, mann_whitney_rank_z

RAW_GENE_INFO = Path("/workspace/peer-benchmark/12-aging-work/raw/gene_info.gz")
SIGNFLIP_CSV = Path("/workspace/host-defense-aging/research/outputs/signflip_203_genes_annotated.csv")
TYSH_MOESM4 = Path("/workspace/host-defense-aging/research/ds_sources/supp/tysh/41586_2026_10542_MOESM4_ESM.xlsx")
ALLEN_DEG_CSV = Path("/workspace/host-defense-aging/research/ds_sources/allen_age_deg2.csv")
HCATA_XLSX = Path("/workspace/host-defense-aging/research/ds_sources/hcata_moesm3.xlsx")


def load_protein_coding_symbols() -> set:
    pc = set()
    with gzip.open(RAW_GENE_INFO, "rt", errors="replace") as fh:
        fh.readline()
        for line in fh:
            p = line.split("\t")
            if len(p) > 9 and p[0] == "9606" and p[9] == "protein-coding":
                pc.add(p[2].strip().upper())
    return pc


def run_qc_and_benchmarks(results_root: Optional[Path] = None) -> Dict:
    if results_root is None:
        results_root = Path(__file__).resolve().parent.parent / "results"
    meta_dir = results_root / "meta"
    panel_sets = load_panel_genesets()
    pc_genes = load_protein_coding_symbols()

    solid_df = pd.read_csv(meta_dir / "meta_solid28.csv").set_index("gene")
    micro_df = pd.read_csv(meta_dir / "meta_geo_microarray12.csv").set_index("gene")
    multi_plat_pc = set(solid_df.index) & pc_genes & set(micro_df.index)

    # 1. Annotation & Microarray-Coverage QC on the 203 GEO-vs-GTEx sign-flipping genes
    sf = pd.read_csv(SIGNFLIP_CSV)
    n_sf = len(sf)
    clone_pat = re.compile(r"^(RP\d+-|AC\d+|AL\d+|AP\d+|CTD-|CTB-|CTA-|CTC-|KB-|LA16c-)", re.I)
    n_clone = int(sf["gene"].astype(str).map(lambda g: bool(clone_pat.match(g))).sum())
    n_pc_sf = int(sf["gene"].astype(str).str.upper().isin(pc_genes).sum())
    n_zero_micro = int((sf["n_microarray_cohorts"] == 0).sum()) if "n_microarray_cohorts" in sf.columns else int(
        (~sf["gene"].astype(str).str.upper().isin(micro_df.index)).sum()
    )
    n_nom_both = int(((sf["geo_p_meta"] <= 0.05) & (sf["gtex_p_meta"] <= 0.05)).sum()) if {"geo_p_meta", "gtex_p_meta"}.issubset(sf.columns) else -1
    n_nom_gtex_only = int(((sf["geo_p_meta"] > 0.05) & (sf["gtex_p_meta"] <= 0.05)).sum()) if {"geo_p_meta", "gtex_p_meta"}.issubset(sf.columns) else -1

    # Protein-coding + microarray-covered sensitivity on solid28 host-defense pathways
    solid_pc = solid_df.loc[solid_df.index.isin(multi_plat_pc)]
    pc_rows = []
    for p in HOST_DEFENSE_PANEL:
        term = p["term"]
        zu_all, _, _ = mann_whitney_rank_z(solid_df["unadj_meta_z"], panel_sets[term])
        zp_all, _, _ = mann_whitney_rank_z(solid_df["ptprc_meta_z"], panel_sets[term])
        zc_all, _, _ = mann_whitney_rank_z(solid_df["comp_meta_z"], panel_sets[term])
        zu_pc, _, n_pc = mann_whitney_rank_z(solid_pc["unadj_meta_z"], panel_sets[term])
        zp_pc, _, _ = mann_whitney_rank_z(solid_pc["ptprc_meta_z"], panel_sets[term])
        zc_pc, _, _ = mann_whitney_rank_z(solid_pc["comp_meta_z"], panel_sets[term])
        pc_rows.append(
            {
                "pathway": p["short"],
                "n_pc_multiplat": n_pc,
                "unadj_z_all": zu_all,
                "unadj_z_pc": zu_pc,
                "ptprc_z_all": zp_all,
                "ptprc_z_pc": zp_pc,
                "comp_z_all": zc_all,
                "comp_z_pc": zc_pc,
                "ptprc_atten_pc_pct": attenuation_pct(zu_pc, zp_pc),
                "comp_atten_pc_pct": attenuation_pct(zu_pc, zc_pc),
            }
        )
    pc_sens_df = pd.DataFrame(pc_rows)
    pc_sens_df.to_csv(results_root / "qc_protein_coding_sensitivity.csv", index=False, float_format="%.4f")

    # 2. Tyshkovskiy et al. (Nature 2026) — Human aging multi-tissue benchmark
    tysh = pd.read_excel(TYSH_MOESM4, sheet_name="(R) Human aging multi-tissue")
    tysh["gene"] = tysh["Gene.symbol"].astype(str).str.upper()
    tysh["tysh_z"] = tysh["Slope"] / tysh["SE"]
    tysh = tysh.dropna(subset=["gene", "tysh_z"]).groupby("gene", as_index=True).mean(numeric_only=True)

    common_t = solid_df.index.intersection(tysh.index)
    rho_tysh_unadj, p_tysh_unadj = stats.spearmanr(
        solid_df.loc[common_t, "unadj_meta_z"], tysh.loc[common_t, "tysh_z"], nan_policy="omit"
    )
    rho_tysh_ptprc, p_tysh_ptprc = stats.spearmanr(
        solid_df.loc[common_t, "ptprc_meta_z"], tysh.loc[common_t, "tysh_z"], nan_policy="omit"
    )
    rho_tysh_comp, p_tysh_comp = stats.spearmanr(
        solid_df.loc[common_t, "comp_meta_z"], tysh.loc[common_t, "tysh_z"], nan_policy="omit"
    )

    # Pathway rank-z in Tyshkovskiy 2026 human multi-tissue table
    tysh_path_rows = []
    for p in HOST_DEFENSE_PANEL:
        zt, pt, nt = mann_whitney_rank_z(tysh["tysh_z"], panel_sets[p["term"]])
        tysh_path_rows.append({"pathway": p["short"], "tysh2026_n_genes": nt, "tysh2026_rank_z": zt, "tysh2026_p": pt})
    tysh_path_df = pd.DataFrame(tysh_path_rows)

    # Also test: among Tyshkovskiy significant positive human aging genes (P.Adjusted <= 0.05, Slope > 0),
    # how many remain significant (q <= 0.05) after PTPRC / Composite adjustment in solid28?
    tysh_sig_up = set(tysh[(tysh["P.Adjusted"] <= 0.05) & (tysh["Slope"] > 0)].index) & set(solid_df.index)
    sub_ts = solid_df.loc[list(tysh_sig_up)]
    tysh_up_n = int(len(sub_ts))
    tysh_up_unadj_sig = int(((sub_ts["unadj_q_bh"] <= 0.05) & (sub_ts["unadj_meta_z"] > 0)).sum())
    tysh_up_ptprc_sig = int(((sub_ts["ptprc_q_bh"] <= 0.05) & (sub_ts["ptprc_meta_z"] > 0)).sum())
    tysh_up_comp_sig = int(((sub_ts["comp_q_bh"] <= 0.05) & (sub_ts["comp_meta_z"] > 0)).sum())

    # 3. Allen Institute / Gong et al. (Nature Oct 2025) — Single-cell human immune-aging DEGs
    allen = pd.read_csv(ALLEN_DEG_CSV, usecols=["AIFI_L3", "gene", "log2fc", "padj", "stat"])
    allen["gene"] = allen["gene"].astype(str).str.upper()
    # Aggregate across immune cell types: mean stat and count of cell types with padj <= 0.05
    allen_agg = (
        allen.groupby("gene")
        .agg(
            allen_mean_stat=("stat", "mean"),
            allen_n_ct_sig=("padj", lambda s: int((s <= 0.05).sum())),
            allen_n_ct_up=("log2fc", lambda s: int((s > 0).sum())),
        )
    )
    common_a = solid_df.index.intersection(allen_agg.index)
    rho_allen_unadj, p_allen_unadj = stats.spearmanr(
        solid_df.loc[common_a, "unadj_meta_z"], allen_agg.loc[common_a, "allen_mean_stat"], nan_policy="omit"
    )
    rho_allen_ptprc, p_allen_ptprc = stats.spearmanr(
        solid_df.loc[common_a, "ptprc_meta_z"], allen_agg.loc[common_a, "allen_mean_stat"], nan_policy="omit"
    )
    rho_allen_comp, p_allen_comp = stats.spearmanr(
        solid_df.loc[common_a, "comp_meta_z"], allen_agg.loc[common_a, "allen_mean_stat"], nan_policy="omit"
    )
    allen_path_rows = []
    for p in HOST_DEFENSE_PANEL:
        za, pa, na = mann_whitney_rank_z(allen_agg["allen_mean_stat"], panel_sets[p["term"]])
        allen_path_rows.append({"pathway": p["short"], "allen2025_n_genes": na, "allen2025_rank_z": za})
    allen_path_df = pd.DataFrame(allen_path_rows)

    # 4. HCATA (Commun. Biol. 2025) — Single-cell multi-tissue pathway NES summary
    hcata_tiss = pd.read_excel(HCATA_XLSX, sheet_name="Figure4")
    hcata_ct = pd.read_excel(HCATA_XLSX, sheet_name="Figure5")
    hcata_immune_mask = hcata_tiss["Description"].astype(str).str.lower().str.contains(
        "interferon|inflammatory|complement|antimicrobial|neutrophil|innate immune|defense response to bacterium|toll-like"
    )
    hcata_tiss_imm = hcata_tiss[hcata_immune_mask]
    hcata_ct_imm = hcata_ct[
        hcata_ct["Description"].astype(str).str.lower().str.contains(
            "interferon|inflammatory|complement|antimicrobial|neutrophil|innate immune|defense response to bacterium|toll-like"
        )
    ]

    # Merge pathway external benchmark table
    t1 = pd.read_csv(results_root / "table1_pathway_attenuation.csv")
    bench_path = (
        t1[["family", "pathway", "solid28_unadj_z", "solid28_ptprc_z", "solid28_comp_z", "solid28_ptprc_atten_pct", "solid28_comp_atten_pct"]]
        .merge(pc_sens_df[["pathway", "unadj_z_pc", "ptprc_z_pc", "comp_z_pc"]], on="pathway")
        .merge(tysh_path_df, on="pathway")
        .merge(allen_path_df, on="pathway")
    )
    bench_path.to_csv(results_root / "benchmark_pathway_crosscheck.csv", index=False, float_format="%.4f")

    # Build concise Table 3 (QC & External Validation summary)
    t3_rows = [
        {"category": "Annotation_QC", "metric": "GEO_vs_GTEx_signflip_genes_total", "value": n_sf, "detail": "Published cross-platform opposite-sign significant genes"},
        {"category": "Annotation_QC", "metric": "Signflip_missing_all_12_microarrays", "value": n_zero_micro, "detail": f"{100.0 * n_zero_micro / max(n_sf, 1):.1f}% absent from all 12 GEO microarrays"},
        {"category": "Annotation_QC", "metric": "Signflip_clone_named_RP11_AC0_etc", "value": n_clone, "detail": f"{100.0 * n_clone / max(n_sf, 1):.1f}% unmapped clone-style locus names"},
        {"category": "Annotation_QC", "metric": "Signflip_protein_coding", "value": n_pc_sf, "detail": f"{100.0 * n_pc_sf / max(n_sf, 1):.1f}% NCBI protein-coding"},
        {"category": "Annotation_QC", "metric": "Signflip_nominal_both_GEO_and_GTEx", "value": n_nom_both, "detail": f"GTEx-only nominal: {n_nom_gtex_only}"},
        {"category": "Annotation_QC", "metric": "Multiplatform_protein_coding_universe", "value": len(multi_plat_pc), "detail": "Genes in solid28, NCBI protein-coding, and GEO microarrays"},
        {"category": "Tyshkovskiy_2026", "metric": "Gene_Spearman_rho_unadjusted", "value": round(float(rho_tysh_unadj), 4), "detail": f"n={len(common_t)} overlapping genes (p={p_tysh_unadj:.2e})"},
        {"category": "Tyshkovskiy_2026", "metric": "Gene_Spearman_rho_PTPRC_adjusted", "value": round(float(rho_tysh_ptprc), 4), "detail": f"n={len(common_t)} overlapping genes (p={p_tysh_ptprc:.2e})"},
        {"category": "Tyshkovskiy_2026", "metric": "Gene_Spearman_rho_Composite_adjusted", "value": round(float(rho_tysh_comp), 4), "detail": f"n={len(common_t)} overlapping genes (p={p_tysh_comp:.2e})"},
        {"category": "Tyshkovskiy_2026", "metric": "Tysh_sig_up_genes_replicated_unadj_vs_ptprc_vs_comp", "value": tysh_up_unadj_sig, "detail": f"Of {tysh_up_n} Tyshkovskiy up genes: unadj={tysh_up_unadj_sig}, PTPRC-adj={tysh_up_ptprc_sig}, Comp-adj={tysh_up_comp_sig}"},
        {"category": "Allen_Gong_2025", "metric": "Gene_Spearman_rho_PBMC_scRNA_unadjusted", "value": round(float(rho_allen_unadj), 4), "detail": f"n={len(common_a)} overlapping genes (p={p_allen_unadj:.2e})"},
        {"category": "Allen_Gong_2025", "metric": "Gene_Spearman_rho_PBMC_scRNA_PTPRC_adjusted", "value": round(float(rho_allen_ptprc), 4), "detail": f"n={len(common_a)} overlapping genes (p={p_allen_ptprc:.2e})"},
        {"category": "Allen_Gong_2025", "metric": "Gene_Spearman_rho_PBMC_scRNA_Composite_adjusted", "value": round(float(rho_allen_comp), 4), "detail": f"n={len(common_a)} overlapping genes (p={p_allen_comp:.2e})"},
        {"category": "HCATA_2025", "metric": "Host_defense_terms_in_HCATA_tissue_and_celltype", "value": int(len(hcata_tiss_imm)), "detail": f"Tissue-level rows={len(hcata_tiss_imm)} (mean NES={hcata_tiss_imm['NES'].mean():.2f}), Cell-type rows={len(hcata_ct_imm)} (mean NES={hcata_ct_imm['NES'].mean():.2f})"},
    ]
    t3 = pd.DataFrame(t3_rows)
    t3.to_csv(results_root / "table3_qc_and_external_validation.csv", index=False)

    print("\n=== TABLE 3: QC & EXTERNAL VALIDATION ===")
    print(t3.to_string(index=False))
    return {"table3": t3, "benchmark_pathways": bench_path, "pc_sensitivity": pc_sens_df}


if __name__ == "__main__":
    run_qc_and_benchmarks()
