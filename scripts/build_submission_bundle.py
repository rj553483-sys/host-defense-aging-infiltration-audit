#!/usr/bin/env python3
"""Assemble the Royal Society Biology Letters ScholarOne submission bundle.

Creates submission_bundle/ inside the repository and the single zip
/workspace/Biology_Letters_Submission_Bundle_Rasmussen_2026.zip.
"""
from __future__ import annotations

import hashlib
import shutil
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MS = ROOT / "manuscript"
FIG = ROOT / "figures"
RES = ROOT / "results"
BUNDLE = ROOT / "submission_bundle"
OUTER_ZIP = Path("/workspace/Biology_Letters_Submission_Bundle_Rasmussen_2026.zip")

FIG_NAMES = {
    "fig1_infiltration_attenuation": "Figure_1",
    "fig2_tissue_and_consortium_stability": "Figure_2",
    "fig3_qc_and_2026_benchmark": "Figure_3",
}

ESM_README = """Electronic Supplementary Material
Sample-level leukocyte adjustment separates parenchymal-intrinsic from infiltration-driven host-defence ageing across human solid organs
Jacob J. Rasmussen, Independent Researcher, Wisconsin, USA (ORCID: 0009-0009-7084-6523)

Repository: https://github.com/rj553483-sys/host-defense-aging-infiltration-audit (release v1.0.1)
Zenodo concept DOI (all versions): https://doi.org/10.5281/zenodo.25632262
Zenodo version 1.0.1 DOI: https://doi.org/10.5281/zenodo.25632489
Licence: CC BY 4.0 (tables and figures); MIT (code, in the repository)

Contents
--------
results/table1_pathway_attenuation.csv
    Table 1 source: Mann-Whitney rank-z, 1,000-permutation BH q-values, PTPRC and
    four-marker ImmuneIndex adjusted z-scores, attenuation (%), whole-blood and
    leave-one-tissue-out ranges for 14 host-defence pathways across 28 non-blood
    solid-organ cohorts (n = 5,927).
results/table2_cohort_tissue_strata.csv
    Table 2 source: matched-tissue living-GEO vs postmortem-GTEx strata and
    sensitivity controls (marker exclusion, GTEx v10 reassignment, protein-coding).
results/table3_qc_and_external_validation.csv
    Table 3 source: annotation/coverage QC of 203 GEO-vs-GTEx sign-flipping genes
    and cross-checks against Tyshkovskiy et al. (Nature 2026), Gong et al.
    (Nature 2025) and HCATA (Commun. Biol. 2025).
results/cohort_regression_summary.json
    Per-cohort sample counts and regression summaries for all 31 cohorts.
results/cohort_de/<cohort>_models.csv
    Gene-level sample-level OLS results (unadjusted, +PTPRC, +ImmuneIndex) for
    each of the 31 cohorts.
results/meta/meta_*.csv
    DerSimonian-Laird random-effects meta-analyses by stratum (all 31, solid-28,
    blood-3, GEO/GTEx subsets, matched tissues).
results/loto_stability_solid28.csv, results/loco_stability_solid28.csv
    Leave-one-tissue-out and leave-one-cohort-out stability results.
results/gene_level_decomposition.csv
    Gene-level decomposition of pathway signals.
results/qc_protein_coding_sensitivity.csv
    Protein-coding-restricted sensitivity control.
results/benchmark_pathway_crosscheck.csv
    External atlas benchmark cross-check values.
results/manifest.json
    SHA-256 checksums of the tracked outputs (verify with
    python scripts/validate_manifest.py from the repository root).

All values in the manuscript tables are generated from these files and checked by
scripts/verify_manuscript_numbers.py in the repository.
"""


def sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def zip_tree(src_dir: Path, zip_path: Path, arc_root: str) -> None:
    if zip_path.exists():
        zip_path.unlink()
    with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as z:
        for p in sorted(src_dir.rglob("*")):
            if p.is_file():
                z.write(p, f"{arc_root}/{p.relative_to(src_dir).as_posix()}")


def main() -> None:
    if BUNDLE.exists():
        shutil.rmtree(BUNDLE)
    BUNDLE.mkdir()

    for name in [
        "Rasmussen_2026_Biology_Letters_Submission.docx",
        "Cover_Letter_Biology_Letters.docx",
        "Rasmussen_2026_Host_Defense_Aging_Preprint.pdf",
    ]:
        shutil.copy2(MS / name, BUNDLE / name)

    for stem, out in FIG_NAMES.items():
        for ext in ("png", "pdf"):
            shutil.copy2(FIG / f"{stem}.{ext}", BUNDLE / f"{out}.{ext}")

    esm_stage = ROOT / ".esm_stage"
    if esm_stage.exists():
        shutil.rmtree(esm_stage)
    shutil.copytree(RES, esm_stage / "results")
    (esm_stage / "ESM_README.txt").write_text(ESM_README, encoding="utf-8")
    zip_tree(esm_stage, BUNDLE / "Electronic_Supplementary_Material.zip", "Electronic_Supplementary_Material")
    shutil.rmtree(esm_stage)

    files = sorted(p.name for p in BUNDLE.iterdir())
    listing = "\n".join(f"| `{n}` | {sha256(BUNDLE / n)[:16]}... |" for n in files)
    checklist = f"""# Biology Letters ScholarOne Submission Checklist

**Manuscript:** Sample-level leukocyte adjustment separates parenchymal-intrinsic from infiltration-driven host-defence ageing across human solid organs
**Author:** Jacob J. Rasmussen, Independent Researcher, Wisconsin, USA (ORCID: 0009-0009-7084-6523; rj553483@gmail.com)
**Article type:** Research Article

## Files to upload in ScholarOne

| ScholarOne item | File |
|---|---|
| Cover letter | `Cover_Letter_Biology_Letters.docx` (1 page) |
| Main document (with continuous line numbers) | `Rasmussen_2026_Biology_Letters_Submission.docx` |
| Figure 1 | `Figure_1.pdf` (vector) or `Figure_1.png` (300 DPI) |
| Figure 2 | `Figure_2.pdf` (vector) or `Figure_2.png` (300 DPI) |
| Figure 3 | `Figure_3.pdf` (vector) or `Figure_3.png` (300 DPI) |
| Electronic supplementary material | `Electronic_Supplementary_Material.zip` |
| Preprint / companion (optional) | `Rasmussen_2026_Host_Defense_Aging_Preprint.pdf` |

## Manuscript facts

- Word count: **2,956 / 3,500** (abstract 194 + body 2,462 + table legends 124 + figure legends 176)
- Abstract: **194 / 200** words
- Displays: 3 figures, 3 tables; 17 Vancouver references; British English
- Keywords (6): human ageing, inflammaging, leukocyte infiltration, host defence, bulk transcriptomics, cross-platform audit

## Data links

- GitHub: https://github.com/rj553483-sys/host-defense-aging-infiltration-audit (release v1.0.1)
- Zenodo concept DOI (all versions): https://doi.org/10.5281/zenodo.25632262
- Zenodo version 1.0.1 DOI: https://doi.org/10.5281/zenodo.25632489

## Bundle contents (SHA-256 prefix)

| File | SHA-256 |
|---|---|
{listing}
"""
    (BUNDLE / "SUBMISSION_CHECKLIST.md").write_text(checklist, encoding="utf-8")

    zip_tree(BUNDLE, OUTER_ZIP, "submission_bundle")
    print(f"Bundle: {BUNDLE}")
    for p in sorted(BUNDLE.iterdir()):
        print(f"  {p.name}  {p.stat().st_size}")
    print(f"Zip: {OUTER_ZIP}  {OUTER_ZIP.stat().st_size}")


if __name__ == "__main__":
    main()
