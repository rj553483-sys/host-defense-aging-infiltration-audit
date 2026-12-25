#!/usr/bin/env python3
"""
Generate 3 publication-grade 300-DPI figures for Royal Society Biology Letters.
Author: Jacob J. Rasmussen (Independent Researcher, Wisconsin, USA; ORCID: 0009-0009-7084-6523)
"""
from __future__ import annotations

from pathlib import Path
from typing import Optional

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9.0,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "xtick.labelsize": 8.4,
        "ytick.labelsize": 8.4,
        "legend.fontsize": 8.2,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.dpi": 300,
        "savefig.dpi": 300,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    }
)

COL_UNADJ = "#4C78A8"     # steel blue
COL_COMP = "#E69F00"      # amber
COL_PTPRC = "#D55E00"     # vermilion
COL_SURVIVE = "#009E73"   # teal/green
COL_NEUTRAL = "#7F7F7F"   # grey
COL_TYSH = "#56B4E9"      # sky blue
COL_ALLEN = "#CC79A7"     # reddish purple


def make_fig1(results_root: Path, fig_dir: Path) -> Path:
    """Figure 1: Sample-level leukocyte-infiltration attenuation across 14 host-defense pathways (28 solid-organ cohorts)."""
    t1 = pd.read_csv(results_root / "table1_pathway_attenuation.csv")
    fam_order = {
        "A_Interferon_Inflammation": 0,
        "B_Complement_Antimicrobial": 1,
        "C_Myeloid_Sensing_Split": 2,
    }
    t1["fam_ord"] = t1["family"].map(fam_order)
    t1 = t1.sort_values(["fam_ord", "solid28_unadj_z"], ascending=[True, False]).reset_index(drop=True)

    # Generous vertical gap between families so family headers sit cleanly above bars
    y_pos = []
    cur_y = 0.0
    prev_fam = None
    for _, r in t1.iterrows():
        if prev_fam is not None and r["family"] != prev_fam:
            cur_y += 1.25
        y_pos.append(cur_y)
        prev_fam = r["family"]
        cur_y += 1.0
    y_pos = np.array(y_pos)
    y_pos = y_pos.max() - y_pos

    fig, ax = plt.subplots(figsize=(9.4, 7.0))

    fam_labels = {
        "A_Interferon_Inflammation": ("Family A: Interferon & Cytokine Inflammation", "#EAF2FA"),
        "B_Complement_Antimicrobial": ("Family B: Complement & Antimicrobial Effectors", "#EAF7F2"),
        "C_Myeloid_Sensing_Split": ("Family C: Myeloid, TLR & Split Innate Programs", "#FDF1EB"),
    }
    for fam, (flab, fcol) in fam_labels.items():
        ys = [y_pos[i] for i in range(len(t1)) if t1.loc[i, "family"] == fam]
        ax.axhspan(min(ys) - 0.42, max(ys) + 0.72, color=fcol, alpha=0.60, zorder=0)
        # Place each family header in the gap ABOVE its shaded band so it never
        # collides with the leftmost markers of the family's first row (Family C).
        ax.text(
            -6.2,
            max(ys) + 0.76,
            flab,
            fontsize=8.2,
            fontweight="bold",
            color="#222222",
            va="bottom",
            ha="left",
        )

    ax.axvline(0.0, color="#333333", lw=1.0, ls="--", zorder=1)
    ax.axvspan(-1.96, 1.96, color="#DDDDDD", alpha=0.35, zorder=0)

    for i, r in t1.iterrows():
        y = y_pos[i]
        zu = r["solid28_unadj_z"]
        zc = r["solid28_comp_z"]
        zp = r["solid28_ptprc_z"]
        line_col = COL_PTPRC if (zu > 0 and zp < 0) else ("#0072B2" if zp >= 2.0 else "#888888")
        ax.plot([zu, zp], [y, y], color=line_col, lw=1.8, alpha=0.78, zorder=2)

        u_sig = r["solid28_unadj_perm_q"] <= 0.05
        c_sig = r["solid28_comp_perm_q"] <= 0.05
        p_sig = r["solid28_ptprc_perm_q"] <= 0.05

        ax.scatter(zu, y, s=56, marker="o", facecolor=COL_UNADJ if u_sig else "white", edgecolor=COL_UNADJ, lw=1.4, zorder=4)
        ax.scatter(zc, y, s=46, marker="s", facecolor=COL_COMP if c_sig else "white", edgecolor=COL_COMP, lw=1.3, zorder=4)
        ax.scatter(zp, y, s=58, marker="D", facecolor=COL_PTPRC if p_sig else "white", edgecolor=COL_PTPRC, lw=1.4, zorder=5)

        att = r["solid28_ptprc_atten_pct"]
        if abs(zu) >= 2.0:
            if zp < 0 and zu > 0:
                txt = f"inverts ({att:.1f}%)"
                tcol = "#B22222"
            elif att < 0:
                txt = f"{att:.1f}% (+{abs(att):.1f}% str.)"
                tcol = "#007A5A"
            else:
                txt = f"{att:.1f}% atten."
                tcol = "#222222"
        else:
            txt = f"inverts (z={zp:+.2f})" if (p_sig and zp < 0) else "n.s."
            tcol = "#B22222" if (p_sig and zp < 0) else "#666666"
        ax.text(15.0, y, txt, va="center", ha="left", fontsize=7.9, fontweight="bold" if tcol != "#666666" else "normal", color=tcol)

    ax.set_yticks(y_pos)
    ax.set_yticklabels(t1["pathway"].tolist())
    ax.set_xlim(-6.5, 21.8)
    ax.set_ylim(-0.65, y_pos.max() + 1.25)
    ax.set_xlabel("Pathway Aging Rank-Enrichment z-score (28 Non-Blood Human Solid-Organ Cohorts, n = 5,927)")
    ax.set_title("Sample-Level Leukocyte Adjustment Separates Parenchymal-Intrinsic vs. Infiltration-Driven Aging", pad=12)
    ax.text(15.0, y_pos.max() + 0.85, "PTPRC atten.", fontsize=8.2, fontweight="bold", color="#222222", ha="left")

    handles = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=COL_UNADJ, markeredgecolor=COL_UNADJ, markersize=7, label="Unadjusted (age + base cov.)"),
        plt.Line2D([0], [0], marker="s", color="w", markerfacecolor=COL_COMP, markeredgecolor=COL_COMP, markersize=6.5, label="+ Composite ImmuneIndex (4 markers)"),
        plt.Line2D([0], [0], marker="D", color="w", markerfacecolor=COL_PTPRC, markeredgecolor=COL_PTPRC, markersize=6.8, label="+ PTPRC (CD45) adjusted"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="white", markeredgecolor="#333333", markersize=6.5, label="Open symbol: 1,000-perm BH q > 0.05"),
    ]
    ax.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=(0.48, -0.10),
        ncol=2,
        frameon=True,
        facecolor="white",
        edgecolor="#CCCCCC",
    )

    fig.tight_layout()
    out = fig_dir / "fig1_infiltration_attenuation.png"
    fig.savefig(out, bbox_inches="tight")
    # Vector PDF companion (embedded TrueType fonts) for journal upload
    fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)
    return out


def make_fig2(results_root: Path, fig_dir: Path) -> Path:
    """Figure 2: (a) Matched-tissue GEO vs GTEx & platform resolution after PTPRC adjustment; (b) LOTO stability & gene-level split."""
    t2 = pd.read_csv(results_root / "table2_cohort_tissue_strata.csv")
    t1 = pd.read_csv(results_root / "table1_pathway_attenuation.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 5.4), gridspec_kw={"width_ratios": [1.22, 1.0]})

    show_paths = [
        "IFN-gamma Response",
        "IFN-alpha Response",
        "Inflammatory Response",
        "Antimicrobial Humoral Resp.",
        "Complement",
        "Neutrophil Degranulation",
        "Innate Immune System",
        "Toll-like Receptor Cascades",
    ]
    strata_cols = [
        ("matched_solid_GEO", "unadj_z", "GEO\nUnadj."),
        ("matched_solid_GTEx", "unadj_z", "GTEx\nUnadj."),
        ("matched_solid_GEO", "ptprc_z", "GEO\n+PTPRC"),
        ("matched_solid_GTEx", "ptprc_z", "GTEx\n+PTPRC"),
        ("geo_microarray12", "ptprc_z", "Array\n+PTPRC"),
        ("geo_rnaseq5", "ptprc_z", "GEO-Seq\n+PTPRC"),
        ("gtex14", "ptprc_z", "GTEx-All\n+PTPRC"),
    ]
    mat = np.zeros((len(show_paths), len(strata_cols)))
    for r_i, p in enumerate(show_paths):
        for c_i, (st, col, _) in enumerate(strata_cols):
            val = t2.loc[(t2["stratum"] == st) & (t2["pathway"] == p), col].values
            mat[r_i, c_i] = val[0] if len(val) else np.nan

    im = ax1.imshow(mat, cmap="RdBu_r", vmin=-8, vmax=12, aspect="auto")
    ax1.set_xticks(range(len(strata_cols)))
    ax1.set_xticklabels([x[2] for x in strata_cols], fontsize=8.0)
    ax1.set_yticks(range(len(show_paths)))
    ax1.set_yticklabels(show_paths, fontsize=8.4)
    ax1.axvline(1.5, color="#111111", lw=1.8)
    ax1.axvline(3.5, color="#555555", lw=1.0, ls="--")

    for r_i in range(mat.shape[0]):
        for c_i in range(mat.shape[1]):
            v = mat[r_i, c_i]
            v_disp = 0.0 if abs(v) < 0.05 else v
            txt = "0.0" if v_disp == 0.0 else f"{v_disp:+.1f}"
            txt_col = "white" if (v > 6.5 or v < -4.5) else "#111111"
            ax1.text(c_i, r_i, txt, ha="center", va="center", fontsize=8.0, fontweight="bold", color=txt_col)

    cbar = fig.colorbar(im, ax=ax1, fraction=0.035, pad=0.02)
    cbar.set_label("Rank-enrichment z", fontsize=8.3)
    ax1.set_title("(a) Living GEO vs. Postmortem GTEx & Platforms", loc="left", pad=12)

    sub1 = t1.set_index("pathway").loc[show_paths].reset_index()
    y = np.arange(len(show_paths))[::-1]
    ax2.axvline(0.0, color="#333333", lw=1.0, ls="--", zorder=1)
    ax2.axvspan(-1.96, 1.96, color="#E5E5E5", alpha=0.45, zorder=0)

    for idx, r in sub1.iterrows():
        yi = y[idx]
        lo = r["loto_ptprc_min_z"]
        hi = r["loto_ptprc_max_z"]
        pt = r["solid28_ptprc_z"]
        col = COL_SURVIVE if pt > 1.96 else (COL_PTPRC if pt < -1.96 else COL_NEUTRAL)
        ax2.plot([lo, hi], [yi, yi], color=col, lw=3.2, alpha=0.45, solid_capstyle="round", zorder=2)
        ax2.scatter(pt, yi, s=56, color=col, edgecolor="#111111", lw=0.7, zorder=4)
        u_cnt = int(r["sig_ptprc_up"])
        d_cnt = int(r["sig_ptprc_down"])
        ax2.text(9.0, yi, f"+{u_cnt} / -{d_cnt}", va="center", ha="left", fontsize=8.0, color="#222222")

    ax2.set_yticks(y)
    # Repeat pathway labels on panel (b) so rows stay identifiable without tracing
    # across the panel (a) colour bar.
    ax2.set_yticklabels(show_paths, fontsize=8.0)
    ax2.tick_params(axis="y", length=0, pad=3)
    ax2.set_xlim(-10.5, 14.5)
    ax2.set_ylim(-0.6, len(show_paths) + 0.15)
    ax2.set_xlabel("PTPRC-Adjusted Rank-z (Point = All 28; Bar = LOTO Range)")
    ax2.set_title("(b) Leave-One-Tissue-Out Stability & Gene Split", loc="left", pad=12)
    ax2.text(9.0, len(show_paths) - 0.35, "Sig. genes (+up / -dn)", fontsize=7.8, fontweight="bold", color="#222222", va="center", ha="left")

    fig.tight_layout(w_pad=1.8)
    out = fig_dir / "fig2_tissue_and_consortium_stability.png"
    fig.savefig(out, bbox_inches="tight")
    # Vector PDF companion (embedded TrueType fonts) for journal upload
    fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)
    return out


def make_fig3(results_root: Path, fig_dir: Path) -> Path:
    """Figure 3: (a) Annotation & microarray-coverage QC of 203 GEO-vs-GTEx sign-flipping genes; (b) 2025-2026 external benchmarks."""
    t3 = pd.read_csv(results_root / "table3_qc_and_external_validation.csv").set_index("metric")
    bp = pd.read_csv(results_root / "benchmark_pathway_crosscheck.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 5.4), gridspec_kw={"width_ratios": [0.92, 1.25]})

    n_tot = float(t3.loc["GEO_vs_GTEx_signflip_genes_total", "value"])
    n_miss = float(t3.loc["Signflip_missing_all_12_microarrays", "value"])
    n_clone = float(t3.loc["Signflip_clone_named_RP11_AC0_etc", "value"])
    n_pc = float(t3.loc["Signflip_protein_coding", "value"])
    n_both = float(t3.loc["Signflip_nominal_both_GEO_and_GTEx", "value"])

    labels_a = [
        "GTEx-only nominal\n(not nominal in GEO)",
        "Absent from all 12\nGEO microarrays",
        "Unmapped clone name\n(RP11-/AC0/CTD-)",
        "NCBI protein-coding\nannotation",
        "Nominal (p <= 0.05)\nin BOTH GEO & GTEx",
    ]
    vals_a = [
        100.0 * (n_tot - n_both) / n_tot,
        100.0 * n_miss / n_tot,
        100.0 * n_clone / n_tot,
        100.0 * n_pc / n_tot,
        100.0 * n_both / n_tot,
    ]
    cnts_a = [int(n_tot - n_both), int(n_miss), int(n_clone), int(n_pc), int(n_both)]
    cols_a = ["#CC6677", "#DDCC77", "#E69F00", "#4C78A8", "#009E73"]

    ya = np.arange(len(labels_a))[::-1]
    ax1.barh(ya, vals_a, height=0.56, color=cols_a, edgecolor="#333333", lw=0.6)
    for yi, v, c in zip(ya, vals_a, cnts_a):
        ax1.text(v + 2.0, yi, f"{v:.1f}% ({c}/203)", va="center", ha="left", fontsize=8.0, fontweight="bold", color="#222222")

    ax1.set_yticks(ya)
    ax1.set_yticklabels(labels_a, fontsize=8.2)
    ax1.set_xlim(0, 136)
    ax1.set_xlabel("Share of 203 GEO-vs-GTEx Sign-Flipping Genes (%)")
    ax1.set_title("(a) Annotation & Coverage Audit of Discordant Genes", loc="left", pad=10)

    sel = [
        "IFN-gamma Response",
        "IFN-alpha Response",
        "Inflammatory Response",
        "Antimicrobial Humoral Resp.",
        "Complement",
        "Neutrophil Degranulation",
        "Innate Immune System",
        "Toll-like Receptor Cascades",
    ]
    sub = bp.set_index("pathway").loc[sel].reset_index()
    yb = np.arange(len(sel))[::-1]
    h = 0.20

    ax2.axvline(0.0, color="#333333", lw=0.9, ls="--", zorder=1)
    ax2.barh(yb + 1.5 * h, sub["solid28_unadj_z"], height=h, color=COL_UNADJ, label="This study: Solid-28 Unadjusted")
    ax2.barh(yb + 0.5 * h, sub["solid28_ptprc_z"], height=h, color=COL_PTPRC, label="This study: Solid-28 +PTPRC")
    ax2.barh(yb - 0.5 * h, sub["tysh2026_rank_z"], height=h, color=COL_TYSH, label="Tyshkovskiy et al. (Nature 2026) Bulk")
    ax2.barh(yb - 1.5 * h, sub["allen2025_rank_z"], height=h, color=COL_ALLEN, label="Gong/Allen et al. (Nature 2025) PBMC scRNA")

    ax2.set_yticks(yb)
    ax2.set_yticklabels(sel, fontsize=8.2)
    ax2.set_xlim(-6.2, 15.2)
    ax2.set_xlabel("Pathway Rank-Enrichment z-score")
    ax2.set_title("(b) Cross-Check Against 2025–2026 Human Aging Atlases", loc="left", pad=10)
    ax2.legend(
        loc="upper center",
        bbox_to_anchor=(0.45, -0.14),
        ncol=2,
        fontsize=7.6,
        frameon=True,
        facecolor="white",
        edgecolor="#CCCCCC",
    )

    fig.tight_layout(w_pad=1.8)
    out = fig_dir / "fig3_qc_and_2026_benchmark.png"
    fig.savefig(out, bbox_inches="tight")
    # Vector PDF companion (embedded TrueType fonts) for journal upload
    fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)
    return out


def generate_all_figures(results_root: Optional[Path] = None, fig_dir: Optional[Path] = None):
    root = Path(__file__).resolve().parent.parent
    if results_root is None:
        results_root = root / "results"
    if fig_dir is None:
        fig_dir = root / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    f1 = make_fig1(results_root, fig_dir)
    f2 = make_fig2(results_root, fig_dir)
    f3 = make_fig3(results_root, fig_dir)
    print(f"Generated figures:\n  {f1}\n  {f2}\n  {f3}", flush=True)


if __name__ == "__main__":
    generate_all_figures()
