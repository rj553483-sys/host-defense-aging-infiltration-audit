# Sample-Level Leukocyte Infiltration vs. Parenchymal-Intrinsic Host-Defense Aging Across Human Solid Organs

**Author:** Jacob J. Rasmussen — Independent Researcher, Wisconsin, USA (ORCID: [0009-0009-7084-6523](https://orcid.org/0009-0009-7084-6523))
**Target Venue:** Royal Society *Biology Letters*

## Key Empirical Findings (28 Non-Blood Human Solid-Organ Cohorts, n = 5,927)
Sample-level OLS adjustment for pan-leukocyte abundance (`PTPRC`/CD45) and a 4-marker leukocyte composite (`PTPRC`, `S100A8`, `S100A9`, `LYZ`) separates bulk host-defense aging into three distinct regimes:
1. **Partially attenuated parenchymal-intrinsic core:** Interferon-gamma (`z = 13.89 -> 7.10`, 48.9% attenuation, `q = 0.0017`), Interferon-alpha (`10.32 -> 5.81`, 43.7%), Inflammatory Response (`10.41 -> 5.33`, 48.8%), and IL-6/JAK/STAT3 (`8.02 -> 4.23`, 47.2%) retain robust positive aging after leukocyte adjustment.
2. **Infiltration-independent antimicrobial humoral core:** Antimicrobial Humoral Response (`GO:0019730`) strengthens after `PTPRC` adjustment (`z = 4.57 -> 5.47`, `-19.8%` attenuation, `q = 0.0017`), while Defense Response to Bacterium (`6.27 -> 5.06`, 19.3%) and Antimicrobial Peptides (`2.62 -> 2.44`, 6.9%) show minimal attenuation. In contrast, Complement collapses (`5.56 -> 1.12`, 79.9% attenuation, `q = 0.276`).
3. **Complete collapse & sign inversion of myeloid/TLR bulk signatures:** Innate Immune System (`+4.14 -> -4.53`, 209% attenuation), Neutrophil Degranulation (`+3.93 -> -4.20`, 207%), and Toll-like Receptor Cascades (`+1.24 -> -3.32`, `q = 0.0031`) invert to significantly *negative* aging once leukocyte abundance is held constant—resolving the apparent living-GEO vs. postmortem-GTEx disagreement (`matched GEO -4.46`, `matched GTEx -3.31`).

## Archival Record
- **GitHub repository:** https://github.com/rj553483-sys/host-defense-aging-infiltration-audit (release `v1.0.2`)
- **Zenodo Concept DOI (all versions):** [https://doi.org/10.5281/zenodo.25632262](https://doi.org/10.5281/zenodo.25632262)
- **Zenodo Version DOI (v1.0.2):** [https://doi.org/10.5281/zenodo.25635104](https://doi.org/10.5281/zenodo.25635104)
- **Zenodo Version DOI (v1.0.0):** [https://doi.org/10.5281/zenodo.25632263](https://doi.org/10.5281/zenodo.25632263)

## Licensing
- Code: MIT License (`LICENSE`)
- Tables, figures, and documentation: CC BY 4.0 (`LICENSE-CC-BY-4.0.txt`)

## Repository Layout
- `manuscript/` — *Biology Letters* submission `.docx` (continuous line numbers), 1-page cover letter, companion PDF preprint, and audit report
- `figures/` — Figures 1–3 as 300-DPI PNG and vector PDF
- `results/` — per-cohort regressions, meta-analyses, pathway tables, stability/QC controls, and `manifest.json`
- `submission_bundle/` — complete Royal Society *Biology Letters* ScholarOne upload set, including `Electronic_Supplementary_Material.zip` and `SUBMISSION_CHECKLIST.md`
- `src/`, `scripts/`, `tests/` — analysis pipeline, document builders, manifest validator, manuscript-to-CSV number verifier, and unit tests

## v1.0.2 Changes
- Cover letter tightened to a single A4 page.
- Figure 1: family headers moved into the gap above each shaded band (the Family C header previously overlapped the Innate Immune System markers).
- Figure 2: pathway labels added to panel (b).
- Vector PDF versions of all three figures added.
- Submission `.docx`: removed the forced page break before Tables that left a nearly blank page.
- Added `submission_bundle/` for ScholarOne upload. No numerical results changed.

