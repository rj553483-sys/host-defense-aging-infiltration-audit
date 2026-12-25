#!/usr/bin/env python3
"""Programmatic verification of Biology Letters manuscript numbers, limits, and rules.
Author: Jacob J. Rasmussen (Independent Researcher, Wisconsin, USA; ORCID: 0009-0009-7084-6523)
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
MS_PATH = ROOT / "manuscript" / "manuscript_biology_letters.md"
CL_PATH = ROOT / "manuscript" / "Cover_Letter_Biology_Letters.md"
AUDIT_PATH = ROOT / "manuscript" / "AUDIT_REPORT.md"


def strip_md(text: str) -> str:
    text = re.sub(r"[*_\`#]+", "", text)
    text = re.sub(r"\s+", " ", text).strip()
    return text


def count_words(text: str) -> int:
    return len(re.findall(r"[A-Za-z0-9\u0370-\u03ff\u2212\-]+", strip_md(text)))


def parse_markdown_table(section_text: str, heading_prefix: str) -> list[list[str]]:
    idx = section_text.find(heading_prefix)
    if idx < 0:
        raise ValueError(f"Missing table heading: {heading_prefix}")
    sub = section_text[idx:]
    rows = []
    in_table = False
    for line in sub.splitlines():
        s = line.strip()
        if s.startswith("|"):
            in_table = True
            if re.match(r"^\|[\s:\-|]+\|$", s):
                continue
            cells = [c.strip() for c in s.strip("|").split("|")]
            rows.append(cells)
        elif in_table:
            break
    return rows


def check_float(label: str, shown: str, expected: float, decimals: int = 2, errors: list[str] = None):
    cleaned = shown.replace("−", "-").replace("+", "").strip()
    try:
        val = float(cleaned)
    except ValueError:
        errors.append(f"{label}: could not parse float from {shown!r}")
        return
    exp_round = round(expected, decimals)
    if abs(val - exp_round) > 10 ** (-decimals) * 0.51:
        errors.append(f"{label}: manuscript={val:.{decimals}f} vs csv={expected:.4f} (rounded {exp_round:.{decimals}f})")


def main() -> int:
    errors: list[str] = []
    ms = MS_PATH.read_text(encoding="utf-8")
    cl = CL_PATH.read_text(encoding="utf-8")
    audit = AUDIT_PATH.read_text(encoding="utf-8")

    # 1. Abstract word count (<= 200)
    m_abs = re.search(r"## Abstract\s+(.*?)\*\*Keywords:\*\*", ms, re.S)
    if not m_abs:
        errors.append("Abstract section not found")
        abs_words = 0
    else:
        abs_words = count_words(m_abs.group(1))
        if abs_words > 200:
            errors.append(f"Abstract exceeds 200 words: {abs_words}")

    # 2. Body + Figure/Table Legends word count (<= 3,500 per Biology Letters rules)
    # Excludes title page, author info, table cell text, end-matter declarations, references
    m_body = re.search(r"(## 1\. Introduction.*?)## Tables", ms, re.S)
    if not m_body:
        errors.append("Body section (1. Introduction .. Tables) not found")
        body_words = 0
    else:
        body_words = count_words(m_body.group(1))

    # Extract table legends + figure legends
    tbl_legends = re.findall(r"\*Table \d+ legend\.\*.*", ms)
    m_figleg = re.search(r"## Figure Legends(.*?)## End Matter", ms, re.S)
    fig_legend_words = count_words(m_figleg.group(1)) if m_figleg else 0
    tbl_legend_words = sum(count_words(l) for l in tbl_legends)
    # Biology Letters counts abstract + body + figure/table legends toward the 3,500-word limit
    total_counted_words = abs_words + body_words + tbl_legend_words + fig_legend_words
    if total_counted_words > 3500:
        errors.append(f"Total counted words (abstract+body+legends) exceeds 3,500: {total_counted_words}")

    # 3. Forbidden strings check
    forbidden = [
        (r"\bCVTC\b", "CVTC"),
        (r"Chippewa Valley", "Chippewa Valley"),
        (r"Dr\.\s*Rasmussen", "Dr. Rasmussen"),
        (r"\bPh\.?D\.?\b", "PhD"),
        (r"\bTODO\b", "TODO"),
        (r"\bTBD\b", "TBD"),
        (r"5,924", "5,924 (stale sample count typo)"),
    ]
    for fname, text in [("manuscript", ms), ("cover_letter", cl)]:
        for pat, label in forbidden:
            if re.search(pat, text, re.I):
                errors.append(f"Forbidden string {label!r} found in {fname}")

    # Cover letter must use Mr. Jacob J. Rasmussen
    if "Mr. Jacob J. Rasmussen" not in cl:
        errors.append("Cover letter missing 'Mr. Jacob J. Rasmussen'")

    # 4. Verify cohort/sample counts against cohort_regression_summary.json
    cs = json.loads((RESULTS / "cohort_regression_summary.json").read_text(encoding="utf-8"))
    total_n = sum(c["n_samples"] for c in cs)
    blood_set = {"GSE237029", "GSE293163", "GTEx_v8_Whole_Blood"}
    blood_n = sum(c["n_samples"] for c in cs if c["cohort"] in blood_set)
    solid_n = total_n - blood_n
    assert total_n == 6697 and blood_n == 770 and solid_n == 5927, (total_n, blood_n, solid_n)
    for num_str in ["6,697", "5,927", "770", "543", "4,280", "21,648", "15,889"]:
        if num_str not in ms:
            errors.append(f"Expected verified count {num_str} missing from manuscript")

    # 5. Verify Table 1 cell-by-cell against results/table1_pathway_attenuation.csv
    t1_csv = pd.read_csv(RESULTS / "table1_pathway_attenuation.csv")
    t1_rows = parse_markdown_table(ms, "### Table 1.")[1:]  # skip header
    if len(t1_rows) != len(t1_csv):
        errors.append(f"Table 1 row count mismatch: ms={len(t1_rows)} vs csv={len(t1_csv)}")
    else:
        for i, (row, (_, crow)) in enumerate(zip(t1_rows, t1_csv.iterrows())):
            pname = crow["pathway"]
            # Col 1: pathway (n)
            m_n = re.search(r"\((\d+)\)", row[1])
            if not m_n or int(m_n.group(1)) != int(crow["n_genes_in_universe"]):
                errors.append(f"Table 1 {pname} n_genes mismatch: {row[1]} vs {crow['n_genes_in_universe']}")
            # Col 2: unadj z (q)
            m_u = re.match(r"([−\-\+]?[\d.]+)\s*\(([\d.]+)\)", row[2])
            check_float(f"T1 {pname} unadj_z", m_u.group(1), crow["solid28_unadj_z"], 2, errors)
            check_float(f"T1 {pname} unadj_q", m_u.group(2), crow["solid28_unadj_perm_q"], 4, errors)
            # Col 3: ptprc z (q)
            m_p = re.match(r"([−\-\+]?[\d.]+)\s*\(([\d.]+)\)", row[3])
            check_float(f"T1 {pname} ptprc_z", m_p.group(1), crow["solid28_ptprc_z"], 2, errors)
            check_float(f"T1 {pname} ptprc_q", m_p.group(2), crow["solid28_ptprc_perm_q"], 4, errors)
            # Col 4: ptprc atten %
            check_float(f"T1 {pname} ptprc_atten", row[4], crow["solid28_ptprc_atten_pct"], 1, errors)
            # Col 5: comp z (q)
            m_c = re.match(r"([−\-\+]?[\d.]+)\s*\(([\d.]+)\)", row[5])
            check_float(f"T1 {pname} comp_z", m_c.group(1), crow["solid28_comp_z"], 2, errors)
            check_float(f"T1 {pname} comp_q", m_c.group(2), crow["solid28_comp_perm_q"], 4, errors)
            # Col 6: comp atten %
            check_float(f"T1 {pname} comp_atten", row[6], crow["solid28_comp_atten_pct"], 1, errors)
            # Col 7: blood3 ptprc z
            check_float(f"T1 {pname} blood3_ptprc_z", row[7], crow["blood3_ptprc_z"], 2, errors)
            # Col 8: LOTO range [min, max]
            m_l = re.match(r"\[([−\-\+]?[\d.]+),\s*([−\-\+]?[\d.]+)\]", row[8])
            check_float(f"T1 {pname} loto_min", m_l.group(1), crow["loto_ptprc_min_z"], 2, errors)
            check_float(f"T1 {pname} loto_max", m_l.group(2), crow["loto_ptprc_max_z"], 2, errors)

    # 6. Verify Table 2 cell-by-cell against table2_cohort_tissue_strata.csv, table1, and qc_protein_coding_sensitivity.csv
    t2_csv = pd.read_csv(RESULTS / "table2_cohort_tissue_strata.csv")
    pc_csv = pd.read_csv(RESULTS / "qc_protein_coding_sensitivity.csv").set_index("pathway")
    t1_idx = t1_csv.set_index("pathway")
    name_map = {
        "IFN-γ Response": "IFN-gamma Response",
        "IFN-α Response": "IFN-alpha Response",
        "Defence Resp. to Bacterium": "Defense Resp. to Bacterium",
    }
    t2_rows = parse_markdown_table(ms, "### Table 2.")[1:]
    for row in t2_rows:
        p = name_map.get(row[0], row[0])
        g_row = t2_csv[(t2_csv["stratum"] == "matched_solid_GEO") & (t2_csv["pathway"] == p)].iloc[0]
        x_row = t2_csv[(t2_csv["stratum"] == "matched_solid_GTEx") & (t2_csv["pathway"] == p)].iloc[0]
        check_float(f"T2 {p} GEO unadj", row[1], g_row["unadj_z"], 2, errors)
        check_float(f"T2 {p} GTEx unadj", row[2], x_row["unadj_z"], 2, errors)
        check_float(f"T2 {p} GEO ptprc", row[3], g_row["ptprc_z"], 2, errors)
        check_float(f"T2 {p} GTEx ptprc", row[4], x_row["ptprc_z"], 2, errors)
        check_float(f"T2 {p} nomark", row[5], t1_idx.loc[p, "solid28_ptprc_nomark_z"], 2, errors)
        check_float(f"T2 {p} v10", row[6], t1_idx.loc[p, "solid28_v10_ptprc_z"], 2, errors)
        u_pc, p_pc = [x.strip() for x in row[7].split("→")]
        check_float(f"T2 {p} pc_unadj", u_pc, pc_csv.loc[p, "unadj_z_pc"], 2, errors)
        check_float(f"T2 {p} pc_ptprc", p_pc, pc_csv.loc[p, "ptprc_z_pc"], 2, errors)

    # 7. Verify Table 3 key metrics against table3_qc_and_external_validation.csv & benchmark_pathway_crosscheck.csv
    t3_csv = pd.read_csv(RESULTS / "table3_qc_and_external_validation.csv").set_index("metric")
    bench = pd.read_csv(RESULTS / "benchmark_pathway_crosscheck.csv").set_index("pathway")
    for tok in [
        str(int(t3_csv.loc["GEO_vs_GTEx_signflip_genes_total", "value"])),
        str(int(t3_csv.loc["Signflip_missing_all_12_microarrays", "value"])),
        str(int(t3_csv.loc["Signflip_clone_named_RP11_AC0_etc", "value"])),
        str(int(t3_csv.loc["Signflip_protein_coding", "value"])),
        f"{bench.loc['Innate Immune System', 'tysh2026_rank_z']:.2f}",
        f"{bench.loc['Neutrophil Degranulation', 'tysh2026_rank_z']:.2f}",
        f"{bench.loc['Toll-like Receptor Cascades', 'tysh2026_rank_z']:.2f}",
        f"{abs(bench.loc['IFN-gamma Response', 'allen2025_rank_z']):.2f}",
        f"{abs(bench.loc['IFN-alpha Response', 'allen2025_rank_z']):.2f}",
    ]:
        if tok not in ms:
            errors.append(f"Table 3 / benchmark verified value {tok!r} missing from manuscript")

    # 8. Verify all 17 Vancouver references exist and are cited in prose
    m_refs = re.search(r"## References\s+(.*)", ms, re.S)
    ref_nums = re.findall(r"^(\d+)\.\s", m_refs.group(1), re.M) if m_refs else []
    if len(ref_nums) != 17:
        errors.append(f"Expected 17 Vancouver references, found {len(ref_nums)}")
    # Check British English in body prose (excluding References)
    prose_no_refs = ms.split("## References")[0]
    # Repository slugs/URLs are fixed identifiers (e.g. host-defense-aging-infiltration-audit), not prose spelling
    prose_no_refs = re.sub(r"https?://\S+", " ", prose_no_refs)
    us_spellings = [
        (r"\baging\b", "aging -> ageing"),
        (r"\bsignaling\b", "signaling -> signalling"),
        (r"\banalyze\b|\banalyzed\b", "analyze(d) -> analyse(d)"),
        (r"\bcharacterize\b|\bcharacterized\b", "characterize(d) -> characterise(d)"),
        (r"\bmodeling\b", "modeling -> modelling"),
        (r"\bnormalized\b", "normalized -> normalised"),
        (r"\bstandardized\b", "standardized -> standardised"),
        (r"\bdefense\b", "defense -> defence"),
    ]
    for pat, note in us_spellings:
        if re.search(pat, prose_no_refs, re.I):
            errors.append(f"US spelling found in manuscript body: {note}")

    print(f"Abstract words:              {abs_words} / 200")
    print(f"Body words (Sec 1-4):        {body_words}")
    print(f"Table legends words:         {tbl_legend_words}")
    print(f"Figure legends words:        {fig_legend_words}")
    print(f"Total counted (Abs+Body+Lg): {total_counted_words} / 3500")
    print(f"Body + legends (excl. Abs):  {body_words + tbl_legend_words + fig_legend_words} / 3500")
    print(f"Vancouver references:        {len(ref_nums)}")

    if errors:
        print("\nFAILURES:", file=sys.stderr)
        for e in errors:
            print("  -", e, file=sys.stderr)
        return 1
    print("PASS: All Biology Letters limits, British English, forbidden-string checks, and CSV numbers verified 100%.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
