#!/usr/bin/env python3
"""Build Biology Letters .docx submission (with continuous line numbers),
Cover Letter .docx, and publication-grade LaTeX companion PDF preprint.
Author: Jacob J. Rasmussen (Independent Researcher, Wisconsin, USA; ORCID: 0009-0009-7084-6523)
"""
from __future__ import annotations

import re
import subprocess
from pathlib import Path

from docx import Document
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_ALIGN_VERTICAL
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Inches, Mm, Pt, RGBColor

ROOT = Path(__file__).resolve().parent.parent
MS_DIR = ROOT / "manuscript"
FIG_DIR = ROOT / "figures"

NAVY = RGBColor(0x1B, 0x36, 0x5D)
SLATE = RGBColor(0x33, 0x4E, 0x68)
BODY_COLOR = RGBColor(0x1A, 0x1A, 0x1A)
MUTED = RGBColor(0x55, 0x55, 0x55)


def _add_styled_run(p, text: str, font_name: str, font_size: float, color, bold: bool, italic: bool, sub: bool = False, sup: bool = False):
    if not text:
        return
    r = p.add_run(text)
    r.font.name = font_name
    r.font.size = Pt(font_size)
    r.font.color.rgb = color
    r.bold = bold
    r.italic = italic
    if sub:
        r.font.subscript = True
    if sup:
        r.font.superscript = True


def _add_math_runs_to_docx(p, math_expr: str, font_name: str, font_size: float, color, base_bold: bool):
    """Render an inline LaTeX math expression cleanly into python-docx runs with Unicode symbols and true sub/superscripts."""
    s = math_expr.strip()
    # Replace common LaTeX macros with clean Unicode / tokens
    replacements = [
        (r"\operatorname{arctanh}", "arctanh"),
        (r"\boldsymbol{\gamma}", "§Bγ§"),
        (r"\mathbf{X}", "§BX§"),
        (r"\mathrm{Age}", "Age"),
        (r"\mathrm{PTPRC}", "§IPTPRC§"),
        (r"\mathrm{ImmuneIndex}", "ImmuneIndex"),
        (r"\mathrm{age}", "age"),
        (r"\mathrm{df}", "§Idf§"),
        (r"\mathrm{adj}", "adj"),
        (r"\mathrm{unadj}", "unadj"),
        (r"\mathrm{count}", "count"),
        (r"\beta", "β"),
        (r"\gamma", "γ"),
        (r"\delta", "δ"),
        (r"\varepsilon", "ε"),
        (r"\epsilon", "ε"),
        (r"\rho", "ρ"),
        (r"\Delta", "Δ"),
        (r"\top", "T"),
        (r"\times", "×"),
        (r"\approx", "≈"),
        (r"\le", "≤"),
        (r"\ge", "≥"),
        (r"\,", " "),
        ("-", "−"),
    ]
    # Handle \sqrt{...} -> √(...)
    s = re.sub(r"\\sqrt\{([^}]+)\}", r"√(\1)", s)
    for k, v in replacements:
        s = s.replace(k, v)
    # Tokenize subscripts _{...} / _x, superscripts ^{...} / ^x, bold/italic markers §B...§ / §I...§
    tok_pat = re.compile(r"(_\{[^}]+\}|_[A-Za-z0-9]+|\^\{[^}]+\}|\^[A-Za-z0-9T−\-]+|§B[^§]+§|§I[^§]+§)")
    pos = 0
    for m in tok_pat.finditer(s):
        if m.start() > pos:
            chunk = s[pos:m.start()]
            # Italicise single Latin letters (y, r, t, z, v, p, q, B, X) cleanly
            _add_math_plain_chunk(p, chunk, font_name, font_size, color, base_bold)
        tok = m.group(0)
        if tok.startswith("_{"):
            _add_styled_run(p, tok[2:-1], font_name, font_size, color, base_bold, italic=False, sub=True)
        elif tok.startswith("_"):
            _add_styled_run(p, tok[1:], font_name, font_size, color, base_bold, italic=True, sub=True)
        elif tok.startswith("^{"):
            _add_styled_run(p, tok[2:-1], font_name, font_size, color, base_bold, italic=False, sup=True)
        elif tok.startswith("^"):
            _add_styled_run(p, tok[1:], font_name, font_size, color, base_bold, italic=False, sup=True)
        elif tok.startswith("§B"):
            _add_styled_run(p, tok[2:-1], font_name, font_size, color, bold=True, italic=False)
        elif tok.startswith("§I"):
            _add_styled_run(p, tok[2:-1], font_name, font_size, color, base_bold, italic=True)
        pos = m.end()
    if pos < len(s):
        _add_math_plain_chunk(p, s[pos:], font_name, font_size, color, base_bold)


def _add_math_plain_chunk(p, chunk: str, font_name: str, font_size: float, color, base_bold: bool):
    # Italicise standalone single-letter math variables (y, r, t, z, v, p, q, B) while keeping operators upright
    parts = re.split(r"(\b[yrtzvpqB]\b)", chunk)
    for part in parts:
        if not part:
            continue
        is_var = bool(re.fullmatch(r"[yrtzvpqB]", part))
        _add_styled_run(p, part, font_name, font_size, color, base_bold, italic=is_var)


def _add_md_inline_runs(p, text: str, font_name: str, font_size: float, base_color, base_bold: bool, base_italic: bool):
    """Parse **bold** (allowing nested *italic* inside) and *italic* into python-docx runs."""
    # First split by **...** allowing single * inside
    bold_pat = re.compile(r"\*\*((?:[^*]|\*(?!\*))+)\*\*")
    pos = 0
    for m in bold_pat.finditer(text):
        if m.start() > pos:
            _add_italic_runs(p, text[pos:m.start()], font_name, font_size, base_color, base_bold, base_italic)
        _add_italic_runs(p, m.group(1), font_name, font_size, base_color, True, base_italic)
        pos = m.end()
    if pos < len(text):
        _add_italic_runs(p, text[pos:], font_name, font_size, base_color, base_bold, base_italic)


def _add_italic_runs(p, text: str, font_name: str, font_size: float, base_color, base_bold: bool, base_italic: bool):
    ital_pat = re.compile(r"\*([^*]+)\*")
    pos = 0
    for m in ital_pat.finditer(text):
        if m.start() > pos:
            _add_styled_run(p, text[pos:m.start()], font_name, font_size, base_color, base_bold, base_italic)
        _add_styled_run(p, m.group(1), font_name, font_size, base_color, base_bold, True)
        pos = m.end()
    if pos < len(text):
        _add_styled_run(p, text[pos:], font_name, font_size, base_color, base_bold, base_italic)


def add_formatted_runs(p, text: str, font_name: str = "Georgia", font_size: float = 10.5, base_color=BODY_COLOR, base_bold: bool = False, base_italic: bool = False):
    """Parse inline LaTeX math ($...$), **bold** (with nested *italic*), and *italic* into styled python-docx runs."""
    math_pat = re.compile(r"\$([^$]+)\$")
    pos = 0
    for m in math_pat.finditer(text):
        if m.start() > pos:
            _add_md_inline_runs(p, text[pos:m.start()], font_name, font_size, base_color, base_bold, base_italic)
        _add_math_runs_to_docx(p, m.group(1), font_name, font_size, base_color, base_bold)
        pos = m.end()
    if pos < len(text):
        _add_md_inline_runs(p, text[pos:], font_name, font_size, base_color, base_bold, base_italic)


def set_cell_shading(cell, fill_hex: str):
    tcPr = cell._tc.get_or_add_tcPr()
    shd = OxmlElement("w:shd")
    shd.set(qn("w:val"), "clear")
    shd.set(qn("w:color"), "auto")
    shd.set(qn("w:fill"), fill_hex)
    tcPr.append(shd)


def set_cell_margins(cell, top=60, bottom=60, left=80, right=80):
    tcPr = cell._tc.get_or_add_tcPr()
    tcMar = OxmlElement("w:tcMar")
    for side, val in [("top", top), ("left", left), ("bottom", bottom), ("right", right)]:
        el = OxmlElement(f"w:{side}")
        el.set(qn("w:w"), str(val))
        el.set(qn("w:type"), "dxa")
        tcMar.append(el)
    tcPr.append(tcMar)


def set_table_booktabs_borders(table):
    tblPr = table._tbl.tblPr
    borders = OxmlElement("w:tblBorders")
    for side, val, sz, color in [
        ("top", "single", "12", "1B365D"),
        ("left", "none", "0", "auto"),
        ("bottom", "single", "12", "1B365D"),
        ("right", "none", "0", "auto"),
        ("insideH", "single", "4", "D9E2EC"),
        ("insideV", "none", "0", "auto"),
    ]:
        el = OxmlElement(f"w:{side}")
        el.set(qn("w:val"), val)
        if sz != "0":
            el.set(qn("w:sz"), sz)
            el.set(qn("w:space"), "0")
            el.set(qn("w:color"), color)
        borders.append(el)
    anchor = tblPr.find(qn("w:tblLayout"))
    if anchor is None:
        anchor = tblPr.find(qn("w:tblLook"))
    if anchor is not None:
        tblPr.insert(list(tblPr).index(anchor), borders)
    else:
        tblPr.append(borders)


def add_page_number_footer(section, left_text: str):
    footer = section.footer
    p = footer.paragraphs[0]
    p.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    r1 = p.add_run(f"{left_text}   |   Page ")
    r1.font.name = "Georgia"
    r1.font.size = Pt(8.5)
    r1.font.color.rgb = MUTED
    run = p.add_run()
    run.font.name = "Georgia"
    run.font.size = Pt(8.5)
    run.font.color.rgb = MUTED
    fld_begin = OxmlElement("w:fldChar")
    fld_begin.set(qn("w:fldCharType"), "begin")
    run._r.append(fld_begin)
    instr = OxmlElement("w:instrText")
    instr.set(qn("xml:space"), "preserve")
    instr.text = " PAGE "
    run._r.append(instr)
    fld_end = OxmlElement("w:fldChar")
    fld_end.set(qn("w:fldCharType"), "end")
    run._r.append(fld_end)


def enable_continuous_line_numbers(section):
    """Enable continuous Word line numbering: <w:lnNumType w:countBy="1" w:restart="continuous"/>."""
    sectPr = section._sectPr
    for existing in sectPr.findall(qn("w:lnNumType")):
        sectPr.remove(existing)
    ln = OxmlElement("w:lnNumType")
    ln.set(qn("w:countBy"), "1")
    ln.set(qn("w:restart"), "continuous")
    pgMar = sectPr.find(qn("w:pgMar"))
    if pgMar is not None:
        sectPr.insert(list(sectPr).index(pgMar) + 1, ln)
    else:
        sectPr.append(ln)


def parse_md_table(lines: list[str]) -> list[list[str]]:
    rows = []
    for line in lines:
        s = line.strip()
        if not s.startswith("|"):
            continue
        if re.match(r"^\|[\s:\-|]+\|$", s):
            continue
        rows.append([c.strip() for c in s.strip("|").split("|")])
    return rows


def add_styled_table(doc: Document, rows: list[list[str]], col_widths_in: list[float], font_size: float = 8.0):
    table = doc.add_table(rows=len(rows), cols=len(rows[0]))
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    table.autofit = False
    set_table_booktabs_borders(table)
    for r_idx, row_data in enumerate(rows):
        tr = table.rows[r_idx]
        trPr = tr._tr.get_or_add_trPr()
        trPr.append(OxmlElement("w:cantSplit"))
        if r_idx == 0:
            trPr.append(OxmlElement("w:tblHeader"))
        for c_idx, val in enumerate(row_data):
            cell = tr.cells[c_idx]
            cell.width = Inches(col_widths_in[c_idx])
            if r_idx == 0:
                set_cell_shading(cell, "1B365D")
            elif r_idx % 2 == 0:
                set_cell_shading(cell, "F4F7FA")
            set_cell_margins(cell, top=55, bottom=55, left=60, right=60)
            cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
            p = cell.paragraphs[0]
            p.paragraph_format.space_before = Pt(0)
            p.paragraph_format.space_after = Pt(0)
            p.paragraph_format.line_spacing = 1.1
            p.alignment = (
                WD_ALIGN_PARAGRAPH.LEFT
                if c_idx <= 1 and len(rows[0]) != 4
                else (
                    WD_ALIGN_PARAGRAPH.LEFT
                    if c_idx in (0, 1, 3) and len(rows[0]) == 4
                    else WD_ALIGN_PARAGRAPH.CENTER
                )
            )
            if len(rows[0]) == 8 and c_idx == 0:
                p.alignment = WD_ALIGN_PARAGRAPH.LEFT
            elif len(rows[0]) == 8 and c_idx > 0:
                p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            add_formatted_runs(
                p,
                val,
                font_name="Georgia",
                font_size=font_size,
                base_color=RGBColor(0xFF, 0xFF, 0xFF) if r_idx == 0 else BODY_COLOR,
                base_bold=(r_idx == 0),
            )
    return table


def fix_zoom_percent(path):
    """python-docx 1.2.0 writes <w:zoom w:val="bestFit"/> without the schema-required
    w:percent attribute; restore it so the .docx passes strict OOXML validation."""
    import zipfile, shutil
    path = str(path)
    tmp = path + ".tmp"
    with zipfile.ZipFile(path) as zin, zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as zout:
        for item in zin.infolist():
            data = zin.read(item.filename)
            if item.filename == "word/settings.xml":
                txt = data.decode("utf-8")
                txt = txt.replace('<w:zoom w:val="bestFit"/>', '<w:zoom w:val="bestFit" w:percent="100"/>')
                data = txt.encode("utf-8")
            zout.writestr(item, data)
    shutil.move(tmp, path)


def build_manuscript_docx():
    ms_text = (MS_DIR / "manuscript_biology_letters.md").read_text(encoding="utf-8")
    doc = Document()

    doc.core_properties.title = "Sample-level leukocyte adjustment separates parenchymal-intrinsic from infiltration-driven host-defence ageing across human solid organs"
    doc.core_properties.author = "Jacob J. Rasmussen"

    section = doc.sections[0]
    section.page_width = Mm(210)
    section.page_height = Mm(297)
    section.top_margin = Inches(0.95)
    section.bottom_margin = Inches(0.95)
    section.left_margin = Inches(1.0)
    section.right_margin = Inches(0.95)
    enable_continuous_line_numbers(section)

    section.different_first_page_header_footer = True
    hdr_p = section.header.paragraphs[0]
    hdr_p.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    hr = hdr_p.add_run("Rasmussen (2026)  —  Leukocyte adjustment in human host-defence ageing")
    hr.font.name = "Georgia"
    hr.font.size = Pt(8.5)
    hr.font.italic = True
    hr.font.color.rgb = MUTED
    add_page_number_footer(section, "Biology Letters Submission")

    normal = doc.styles["Normal"]
    normal.font.name = "Georgia"
    normal.font.size = Pt(10.5)
    normal.font.color.rgb = BODY_COLOR

    lines = ms_text.splitlines()
    title_text = lines[0].lstrip("# ").strip()
    p_title = doc.add_paragraph()
    p_title.paragraph_format.space_before = Pt(0)
    p_title.paragraph_format.space_after = Pt(10)
    p_title.paragraph_format.line_spacing = 1.2
    add_formatted_runs(p_title, title_text, font_size=15, base_color=NAVY, base_bold=True)
    i = 1

    fig_map = {
        "**Figure 1.**": FIG_DIR / "fig1_infiltration_attenuation.png",
        "**Figure 2.**": FIG_DIR / "fig2_tissue_and_consortium_stability.png",
        "**Figure 3.**": FIG_DIR / "fig3_qc_and_2026_benchmark.png",
    }
    table_widths = {
        9: [0.95, 1.35, 0.72, 0.72, 0.50, 0.72, 0.50, 0.52, 0.72],
        8: [1.35, 0.68, 0.68, 0.68, 0.68, 0.68, 0.68, 0.85],
        4: [1.15, 1.55, 0.95, 2.60],
    }
    s9 = sum(table_widths[9])
    table_widths[9] = [w * 6.25 / s9 for w in table_widths[9]]

    in_refs = False
    while i < len(lines):
        s = lines[i].strip()
        if not s or s == "---":
            i += 1
            continue
        if s.startswith("## "):
            heading = s[3:].strip()
            if heading == "Figure Legends":
                doc.add_page_break()
            if heading == "References":
                in_refs = True
            p = doc.add_paragraph()
            p.paragraph_format.space_before = Pt(12)
            p.paragraph_format.space_after = Pt(5)
            p.paragraph_format.keep_with_next = True
            add_formatted_runs(p, heading, font_size=12, base_color=NAVY, base_bold=True)
            i += 1
            continue
        if s.startswith("### "):
            sub = s[4:].strip()
            if sub.startswith("Table 3."):
                doc.add_page_break()
            p = doc.add_paragraph()
            p.paragraph_format.space_before = Pt(9)
            p.paragraph_format.space_after = Pt(4)
            p.paragraph_format.keep_with_next = True
            add_formatted_runs(p, sub, font_size=10.5, base_color=SLATE, base_bold=True)
            i += 1
            continue
        if s.startswith("|"):
            tbl_lines = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                tbl_lines.append(lines[i])
                i += 1
            rows = parse_md_table(tbl_lines)
            ncols = len(rows[0])
            fsize = 7.4 if ncols == 9 else (7.6 if ncols == 8 else 8.2)
            add_styled_table(doc, rows, table_widths[ncols], font_size=fsize)
            continue
        matched_fig = None
        for prefix, fpath in fig_map.items():
            if s.startswith(prefix):
                matched_fig = fpath
                break
        if matched_fig is not None:
            p_img = doc.add_paragraph()
            p_img.alignment = WD_ALIGN_PARAGRAPH.CENTER
            p_img.paragraph_format.space_before = Pt(6)
            p_img.paragraph_format.space_after = Pt(4)
            p_img.paragraph_format.keep_with_next = True
            p_img.add_run().add_picture(str(matched_fig), width=Inches(6.05))
            p_leg = doc.add_paragraph()
            p_leg.paragraph_format.space_before = Pt(0)
            p_leg.paragraph_format.space_after = Pt(12)
            p_leg.paragraph_format.line_spacing = 1.25
            add_formatted_runs(p_leg, s, font_size=9.2, base_color=BODY_COLOR)
            i += 1
            continue
        p = doc.add_paragraph()
        if in_refs:
            p.paragraph_format.space_before = Pt(0)
            p.paragraph_format.space_after = Pt(3)
            p.paragraph_format.line_spacing = 1.15
            p.paragraph_format.left_indent = Inches(0.28)
            p.paragraph_format.first_line_indent = Inches(-0.28)
            add_formatted_runs(p, s, font_size=9.0)
        elif s.startswith("*Table ") and "legend.*" in s:
            p.paragraph_format.space_before = Pt(4)
            p.paragraph_format.space_after = Pt(10)
            p.paragraph_format.line_spacing = 1.2
            add_formatted_runs(p, s, font_size=9.0, base_color=MUTED)
        elif s.startswith(("**Author:**", "**Affiliation:**", "**ORCID:**", "**Correspondence:**", "**Target Journal:**", "**Article Type:**", "**Subject Area:**")):
            p.paragraph_format.space_before = Pt(0)
            p.paragraph_format.space_after = Pt(2)
            p.paragraph_format.line_spacing = 1.15
            add_formatted_runs(p, s, font_size=9.8)
        else:
            p.paragraph_format.space_before = Pt(0)
            p.paragraph_format.space_after = Pt(6)
            p.paragraph_format.line_spacing = 1.45
            add_formatted_runs(p, s, font_size=10.3)
        i += 1

    out_path = MS_DIR / "Rasmussen_2026_Biology_Letters_Submission.docx"
    doc.save(str(out_path))
    fix_zoom_percent(out_path)
    print(f"Wrote {out_path}")


def build_cover_letter_docx():
    """Cover letter laid out to fit on exactly one A4 page with balanced margins."""
    cl_text = (MS_DIR / "Cover_Letter_Biology_Letters.md").read_text(encoding="utf-8")
    doc = Document()
    doc.core_properties.title = "Cover Letter — Biology Letters Submission"
    doc.core_properties.author = "Jacob J. Rasmussen"

    section = doc.sections[0]
    section.page_width = Mm(210)
    section.page_height = Mm(297)
    section.top_margin = Inches(0.8)
    section.bottom_margin = Inches(0.7)
    section.left_margin = Inches(0.85)
    section.right_margin = Inches(0.85)

    normal = doc.styles["Normal"]
    normal.font.name = "Georgia"
    normal.font.size = Pt(10.5)

    blocks = cl_text.strip().split("\n\n")
    for bi, block in enumerate(blocks):
        p = doc.add_paragraph()
        sublines = [ln.rstrip() for ln in block.splitlines()]
        is_list_item = bool(re.match(r"^\d+\.\s", sublines[0]))
        is_address = bi == 1
        is_signature = bi >= len(blocks) - 1
        compact = is_address or is_signature or block.strip() in ("Dear Editor,", "Yours sincerely,")
        p.paragraph_format.space_before = Pt(0)
        p.paragraph_format.space_after = Pt(2 if compact else (4 if is_list_item else 6))
        p.paragraph_format.line_spacing = 1.06 if compact else 1.12
        if is_list_item:
            p.paragraph_format.left_indent = Inches(0.25)
            p.paragraph_format.first_line_indent = Inches(-0.25)
        if block.strip() == "Dear Editor,":
            p.paragraph_format.space_before = Pt(6)
        if bi == 2:
            p.paragraph_format.space_before = Pt(6)
        if block.strip() == "Yours sincerely,":
            p.paragraph_format.space_before = Pt(2)
            p.paragraph_format.space_after = Pt(8)
        for idx_l, ln in enumerate(sublines):
            if idx_l > 0:
                p.add_run().add_break()
            add_formatted_runs(p, ln, font_size=10.0)

    out_path = MS_DIR / "Cover_Letter_Biology_Letters.docx"
    doc.save(str(out_path))
    fix_zoom_percent(out_path)
    print(f"Wrote {out_path}")


def _escape_non_math_latex(text: str) -> str:
    """Convert non-math markdown text to clean LaTeX, preserving nested *italic* inside **bold**."""
    s = text.replace("\\", "\\textbackslash{}")
    s = s.replace("&", "\\&").replace("%", "\\%").replace("#", "\\#").replace("_", "\\_")
    s = s.replace("≥", "$\\geq$").replace("≤", "$\\leq$").replace("×", "$\\times$").replace("→", "$\\rightarrow$").replace("≈", "$\\approx$")
    s = s.replace("γ", "$\\gamma$").replace("α", "$\\alpha$").replace("β", "$\\beta$").replace("δ", "$\\delta$").replace("ε", "$\\varepsilon$").replace("ρ", "$\\rho$").replace("Δ", "$\\Delta$")
    s = s.replace("−", "$-$").replace("–", "--").replace("—", "---")
    # Convert **bold** allowing single *italic* inside, BEFORE converting *italic*
    s = re.sub(r"\*\*((?:[^*]|\*(?!\*))+)\*\*", lambda m: "\\textbf{" + re.sub(r"\*([^*]+)\*", r"\\textit{\1}", m.group(1)) + "}", s)
    s = re.sub(r"\*([^*]+)\*", r"\\textit{\1}", s)
    return s


def md_to_latex_inline(text: str) -> str:
    """Pass inline LaTeX math ($...$) verbatim and convert surrounding Markdown cleanly."""
    parts = []
    math_pat = re.compile(r"\$([^$]+)\$")
    pos = 0
    for m in math_pat.finditer(text):
        if m.start() > pos:
            parts.append(_escape_non_math_latex(text[pos:m.start()]))
        parts.append("$" + m.group(1) + "$")
        pos = m.end()
    if pos < len(text):
        parts.append(_escape_non_math_latex(text[pos:]))
    return "".join(parts)


def build_preprint_pdf():
    ms_text = (MS_DIR / "manuscript_biology_letters.md").read_text(encoding="utf-8")
    lines = ms_text.splitlines()
    title = md_to_latex_inline(lines[0].lstrip("# ").strip())

    i = 1
    in_meta = True
    in_refs = False
    fig_map = {
        "**Figure 1.**": ("figures/fig1_infiltration_attenuation.pdf", "fig1"),
        "**Figure 2.**": ("figures/fig2_tissue_and_consortium_stability.pdf", "fig2"),
        "**Figure 3.**": ("figures/fig3_qc_and_2026_benchmark.pdf", "fig3"),
    }

    tex_parts = [
        r"\documentclass[10pt,a4paper]{article}",
        r"\input{glyphtounicode}",
        r"\pdfgentounicode=1",
        r"\usepackage[margin=2.0cm,top=2.2cm,bottom=2.2cm]{geometry}",
        r"\usepackage[T1]{fontenc}",
        r"\usepackage[utf8]{inputenc}",
        r"\usepackage{lmodern}",
        r"\usepackage{microtype}",
        r"\usepackage{amsmath,amssymb,bm}",
        r"\usepackage{graphicx}",
        r"\usepackage{booktabs}",
        r"\usepackage{makecell}",
        r"\usepackage{tabularx}",
        r"\usepackage{array}",
        r"\usepackage{xcolor}",
        r"\usepackage[hidelinks]{hyperref}",
        r"\usepackage{fancyhdr}",
        r"\usepackage{titlesec}",
        r"\usepackage{parskip}",
        r"\usepackage{needspace}",
        r"\definecolor{navy}{HTML}{1B365D}",
        r"\definecolor{slate}{HTML}{334E68}",
        r"\titleformat{\section}{\large\bfseries\color{navy}}{}{0em}{}",
        r"\titleformat{\subsection}{\normalsize\bfseries\color{slate}}{}{0em}{}",
        r"\pagestyle{fancy}",
        r"\fancyhf{}",
        r"\fancyhead[R]{\small\itshape\color{slate} Rasmussen (2026) --- Leukocyte adjustment in human host-defence ageing}",
        r"\fancyfoot[C]{\small\thepage}",
        r"\renewcommand{\headrulewidth}{0.4pt}",
        r"\begin{document}",
        r"\thispagestyle{plain}",
        f"{{\\Large\\bfseries\\color{{navy}} {title}}}\\par\\vspace{{6pt}}",
        r"{\normalsize\bfseries Jacob J. Rasmussen}\par",
        r"{\small Independent Researcher, Wisconsin, USA \quad $|$ \quad ORCID: 0009-0009-7084-6523 \quad $|$ \quad \texttt{rj553483@gmail.com}}\par",
        r"{\small\itshape Target Venue: Biology Letters (Royal Society) \quad $|$ \quad Preprint Companion (v1.0.3), 25 December 2026}\par",
        r"\vspace{4pt}\hrule\vspace{8pt}",
    ]

    fig_count = 0
    while i < len(lines):
        s = lines[i].strip()
        if not s or s == "---":
            i += 1
            continue
        if in_meta:
            if s.startswith("## Abstract"):
                in_meta = False
            else:
                i += 1
                continue
        if s.startswith("## "):
            h = s[3:].strip()
            if h == "References":
                in_refs = True
                tex_parts.append(r"\clearpage\section*{References}")
                tex_parts.append(r"\begin{small}\begin{enumerate}\setlength{\itemsep}{2pt}")
            elif h == "Tables":
                tex_parts.append(r"\vspace{8pt}\needspace{22\baselineskip}\section*{Tables}")
            elif h == "Figure Legends":
                tex_parts.append(r"\clearpage\section*{Figures}")
            elif h == "End Matter":
                tex_parts.append(r"\clearpage\section*{End Matter}")
            else:
                tex_parts.append(f"\\needspace{{5\\baselineskip}}\\section*{{{md_to_latex_inline(h)}}}")
            i += 1
            continue
        if s.startswith("### "):
            sub = s[4:].strip()
            if sub.startswith("Table 2."):
                tex_parts.append(r"\clearpage")
            elif sub.startswith("Table 3."):
                tex_parts.append(r"\vspace{12pt}\needspace{20\baselineskip}")
            tex_parts.append(f"\\subsection*{{{md_to_latex_inline(sub)}}}")
            i += 1
            continue
        if s.startswith("|"):
            tbl_lines = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                tbl_lines.append(lines[i])
                i += 1
            rows = parse_md_table(tbl_lines)
            ncols = len(rows[0])
            if ncols == 9:
                colspec = "llccccccc"
                fsize = r"\scriptsize"
                tabsep = "3.5pt"
            elif ncols == 8:
                colspec = "lccccccc"
                fsize = r"\scriptsize"
                tabsep = "3.5pt"
            else:
                colspec = r"llcp{6.4cm}"
                fsize = r"\footnotesize"
                tabsep = "5pt"
            tex_parts.append(r"\begin{center}" + fsize + f"\\renewcommand{{\\arraystretch}}{{1.18}}\\setlength{{\\tabcolsep}}{{{tabsep}}}")
            tex_parts.append(f"\\resizebox{{\\textwidth}}{{!}}{{\\begin{{tabular}}{{{colspec}}}")
            tex_parts.append(r"\toprule")
            def _fmt_hdr(c: str, nc: int) -> str:
                if nc == 8:
                    c2 = c.replace(" unadj. ", "||unadj. ").replace(" +*PTPRC* ", "||+*PTPRC* ").replace(" +*PTPRC*", "||+*PTPRC*").replace(" unadj. →", "||unadj. →")
                    parts_h = [f"\\textbf{{{md_to_latex_inline(p)}}}" for p in c2.split("||")]
                    return "\\makecell{" + "\\\\".join(parts_h) + "}" if len(parts_h) > 1 else parts_h[0]
                return f"\\textbf{{{md_to_latex_inline(c)}}}"
            tex_parts.append(" & ".join(_fmt_hdr(c, ncols) for c in rows[0]) + r" \\")
            tex_parts.append(r"\midrule")
            for r in rows[1:]:
                tex_parts.append(" & ".join(md_to_latex_inline(c) for c in r) + r" \\")
            tex_parts.append(r"\bottomrule\end{tabular}}")
            tex_parts.append(r"\end{center}\vspace{2pt}")
            continue
        matched_fig = None
        for prefix, info in fig_map.items():
            if s.startswith(prefix):
                matched_fig = info
                break
        if matched_fig is not None:
            rel_path, _ = matched_fig
            fig_count += 1
            if fig_count > 1:
                tex_parts.append(r"\clearpage")
            tex_parts.append(r"\begin{center}")
            tex_parts.append(f"\\includegraphics[width=0.96\\textwidth,height=0.72\\textheight,keepaspectratio]{{{ROOT / rel_path}}}")
            tex_parts.append(r"\end{center}\vspace{4pt}")
            tex_parts.append(f"{{\\small {md_to_latex_inline(s)}}}\\par\\vspace{{10pt}}")
            i += 1
            continue
        if in_refs:
            ref_txt = re.sub(r"^\d+\.\s*", "", s)
            tex_parts.append(f"\\item {md_to_latex_inline(ref_txt)}")
            i += 1
            continue
        if s.startswith("*Table ") and "legend.*" in s:
            tex_parts.append(f"{{\\footnotesize {md_to_latex_inline(s)}}}\\par\\vspace{{10pt}}")
            i += 1
            continue
        tex_parts.append(md_to_latex_inline(s) + r"\par")
        i += 1

    if in_refs:
        tex_parts.append(r"\end{enumerate}\end{small}")
    tex_parts.append(r"\end{document}")

    tex_path = MS_DIR / "Rasmussen_2026_Host_Defense_Aging_Preprint.tex"
    tex_path.write_text("\n".join(tex_parts) + "\n", encoding="utf-8")
    log_path = tex_path.with_suffix(".log")
    for pass_num in (1, 2):
        res = subprocess.run(
            ["pdflatex", "-interaction=nonstopmode", "-output-directory", str(MS_DIR), str(tex_path)],
            capture_output=True, text=True, check=False
        )
        if res.returncode != 0:
            print(res.stdout[-2500:])
            raise RuntimeError(f"pdflatex failed on pass {pass_num}")
    log_txt = log_path.read_text(encoding="utf-8", errors="replace") if log_path.exists() else ""
    missing_chars = [ln for ln in log_txt.splitlines() if "Missing character" in ln]
    if missing_chars:
        raise RuntimeError(f"pdflatex reported missing characters: {missing_chars[:5]}")
    for ext in (".aux", ".log", ".out"):
        p = tex_path.with_suffix(ext)
        if p.exists():
            p.unlink()
    print(f"Wrote {tex_path.with_suffix('.pdf')} (0 missing characters)")


if __name__ == "__main__":
    build_manuscript_docx()
    build_cover_letter_docx()
    build_preprint_pdf()
