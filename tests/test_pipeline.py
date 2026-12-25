"""Verification test suite for Host-Defense Leukocyte-Infiltration Aging Audit.
Author: Jacob J. Rasmussen (Independent Researcher, Wisconsin, USA; ORCID: 0009-0009-7084-6523)
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from src.meta_analysis import dl_pool_matrix, t_to_fisher_z
from src.pathway_audit import attenuation_pct, load_panel_genesets, mann_whitney_rank_z

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"


def test_math_invariants_dl_and_fisher_z():
    z, v = t_to_fisher_z(np.array([0.0, 3.0, -3.0]), df=50)
    assert np.isclose(z[0], 0.0)
    assert np.isclose(z[1], -z[2])
    assert np.isclose(v, 1.0 / 49.0)

    # Identical positive studies should pool with I2 = 0 and positive meta_z
    Z = np.full((2, 10), 0.25)
    V = np.full(10, 0.02)
    res = dl_pool_matrix(Z, V, min_k=10)
    assert np.allclose(res["I2_pct"], 0.0)
    assert np.allclose(res["theta_re"], 0.25)
    assert np.all(res["meta_z"] > 5.0)


def test_all_31_cohorts_present_and_baseline_parity():
    reg = json.loads((RESULTS / "cohort_regression_summary.json").read_text())
    assert len(reg) == 31
    geo_rows = [r for r in reg if not r["cohort"].startswith("GTEx_")]
    gtex_rows = [r for r in reg if r["cohort"].startswith("GTEx_")]
    assert len(geo_rows) == 17
    assert len(gtex_rows) == 14
    # All 17 GEO cohorts reproduce baseline t-stats to CSV rounding precision (< 1e-4)
    for r in geo_rows:
        assert r["baseline_max_abs_dt"] < 1e-4, f"{r['cohort']} dt={r['baseline_max_abs_dt']}"
    # 30 of 31 cohorts have PTPRC (only GSE214476 endothelial lacks PTPRC)
    assert sum(1 for r in reg if r["has_ptprc"]) == 30


def test_table1_completeness_and_invariants():
    t1 = pd.read_csv(RESULTS / "table1_pathway_attenuation.csv")
    assert len(t1) == 14
    req_cols = [
        "solid28_unadj_z", "solid28_ptprc_z", "solid28_ptprc_atten_pct", "solid28_ptprc_perm_q",
        "solid28_comp_z", "solid28_comp_atten_pct", "solid28_comp_perm_q",
        "solid28_ptprc_nomark_z", "solid28_v10_ptprc_z", "loto_ptprc_min_z", "loto_ptprc_max_z",
    ]
    for c in req_cols:
        assert t1[c].notna().all(), f"NaN in {c}"
        assert np.isfinite(t1[c].values).all(), f"Inf in {c}"

    # Verify attenuation formula exactness
    for _, r in t1.iterrows():
        calc = attenuation_pct(r["solid28_unadj_z"], r["solid28_ptprc_z"])
        assert np.isclose(calc, r["solid28_ptprc_atten_pct"], atol=1e-2)
        assert 0.0 <= r["solid28_ptprc_perm_q"] <= 1.0
        assert r["loto_ptprc_min_z"] <= r["loto_ptprc_max_z"]

    # Marker-excluded & GTEx v10 sensitivity parity
    assert float((t1["solid28_ptprc_z"] - t1["solid28_ptprc_nomark_z"]).abs().max()) < 0.35
    assert float((t1["solid28_ptprc_z"] - t1["solid28_v10_ptprc_z"]).abs().max()) < 0.15


def test_table1_recomputes_from_meta_solid28():
    t1 = pd.read_csv(RESULTS / "table1_pathway_attenuation.csv").set_index("pathway")
    solid = pd.read_csv(RESULTS / "meta" / "meta_solid28.csv").set_index("gene")
    sets = load_panel_genesets()
    for p, row in t1.iterrows():
        zu, _, _ = mann_whitney_rank_z(solid["unadj_meta_z"], sets[row["term"]])
        zp, _, _ = mann_whitney_rank_z(solid["ptprc_meta_z"], sets[row["term"]])
        assert np.isclose(zu, row["solid28_unadj_z"], atol=1e-3), f"{p} unadj mismatch"
        assert np.isclose(zp, row["solid28_ptprc_z"], atol=1e-3), f"{p} ptprc mismatch"


def test_table2_and_table3_integrity():
    t2 = pd.read_csv(RESULTS / "table2_cohort_tissue_strata.csv")
    t3 = pd.read_csv(RESULTS / "table3_qc_and_external_validation.csv").set_index("metric")
    assert len(t2) == 24 * 14
    assert t2["unadj_z"].notna().all()
    assert t2["ptprc_z"].notna().all()
    assert int(t3.loc["GEO_vs_GTEx_signflip_genes_total", "value"]) == 203
    assert int(t3.loc["Signflip_nominal_both_GEO_and_GTEx", "value"]) == 2
    assert int(t3.loc["Signflip_missing_all_12_microarrays", "value"]) == 157


def test_figures_and_sha256_manifest():
    manifest = json.loads((RESULTS / "manifest.json").read_text())["files"]
    assert len(manifest) == 14
    for rel, meta in manifest.items():
        p = ROOT / rel
        assert p.exists(), f"Missing {rel}"
        h = hashlib.sha256(p.read_bytes()).hexdigest()
        assert h == meta["sha256"], f"Checksum mismatch for {rel}"
    for fn in [
        "fig1_infiltration_attenuation.png",
        "fig2_tissue_and_consortium_stability.png",
        "fig3_qc_and_2026_benchmark.png",
    ]:
        p = FIGURES / fn
        assert p.stat().st_size > 50_000, f"Figure too small: {fn}"
