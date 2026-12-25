# Independent Adversarial Self-Audit Report

**Manuscript:** *Sample-level leukocyte adjustment separates parenchymal-intrinsic from infiltration-driven host-defence ageing across human solid organs*  
**Author:** Jacob J. Rasmussen (Independent Researcher, Wisconsin, USA; ORCID: 0009-0009-7084-6523)  
**Audit Date:** 25 December 2026  

---

## 1. Ground-Truth Numerical & Code Integrity Audit

### Caught and Fixed During Phase 2 Pre-Compilation Audit
- **Sample-count label mismatch (5,924 vs. 5,927):** Direct summation of n_samples across all 31 cohorts in results/cohort_regression_summary.json yields **6,697** total samples; subtracting the 3 whole-blood cohorts (GSE237029 n = 9, GSE293163 n = 15, GTEx_v8_Whole_Blood n = 746; total n = 770) yields exactly **5,927** non-blood solid-organ samples (15 GEO solid cohorts n = 582; 13 GTEx solid tissues n = 5,345). Earlier drafts of README.md and src/figures.py (x-axis label of Figure 1) contained a hardcoded typo n = 5,924. Both files were corrected to n = 5,927, Figure 1 was regenerated, results/manifest.json was updated via validate_manifest.py --write, and all 14 SHA-256 checksums + 6/6 pytest tests passed.

### Verified Unchanged Outputs
- Every z-score, attenuation percentage, 1,000-permutation BH q-value, LOTO range, matched-tissue GEO/GTEx z-score, marker-exclusion control, GTEx v10 reassignment count (2 of 6,091 samples: 1 Lung, 1 Brain Cortex), annotation QC breakdown (203 total; 201 GTEx-only; 157 missing from all 12 microarrays; 108 clone names; 45 protein-coding; 2 nominal in both), and external atlas cross-check (Tyshkovskiy Nature 2026, Gong Nature 2025, HCATA Commun. Biol. 2025) is programmatically verified against results/*.csv and results/cohort_regression_summary.json by scripts/verify_manuscript_numbers.py.

---

## 2. Methodological & Statistical Adversarial Critique (Explicitly Addressed in Discussion)

### Critique 1: Divergent Attenuation Between PTPRC and 4-Marker ImmuneIndex
- **Observation:** Across Family A (interferon/inflammation) and Family C (myeloid/TLR), single-marker PTPRC adjustment produces stronger attenuation than the 4-marker ImmuneIndex composite (e.g., IFN-γ: 48.9% vs. 26.3%; Neutrophil Degranulation: z = −4.20 vs. −1.38). Conversely, for Antimicrobial Humoral Response (GO:0019730), PTPRC strengthens the signal (−19.8% attenuation, z = 4.57 to 5.47) whereas ImmuneIndex mildly attenuates it (+12.7%, z = 4.57 to 3.99).
- **Root Cause & Resolution:** PTPRC (CD45) is a pan-leukocyte transcript capturing lymphoid, monocytic, and granulocytic infiltration broadly, whereas S100A8, S100A9, and LYZ are heavily myeloid-enriched and also expressed in mucosal/epithelial antimicrobial programmes (LYZ itself belongs to GO:0019730 and flips to z = −4.12 under PTPRC adjustment). Averaging PTPRC with S100A8/A9/LYZ dilutes pan-leukocyte variance for lymphoid/interferon pathways while partially absorbing epithelial antimicrobial variance.
- **Zero-Circularity Proof:** Removing all four covariate markers (PTPRC, S100A8, S100A9, LYZ) from every pathway gene set shifts PTPRC-adjusted rank-z by at most |Δz| = 0.27 (and <=0.48 for ImmuneIndex), and increases Antimicrobial Humoral Response from 5.47 to 5.72. Reported explicitly in Table 2 and Discussion.

### Critique 2: Bulk Regression Collider and Overadjustment Caveats
- **Risk:** Conditioning an OLS regression on an endogenous bulk transcript (PTPRC) can cause overadjustment (if parenchymal ageing recruits leukocytes via CXCL9/CCL5, PTPRC sits on a causal path) or collider/ratio-induced negative partial correlations (if a myeloid transcript rises less steeply with age than PTPRC, conditioning on PTPRC produces a negative residual age slope).
- **Mitigation & Framing:** The manuscript avoids causal claims about single-cell mechanisms from bulk regression alone, explicitly flags overadjustment and collider risk in Section 4, and anchors interpretation on two independent single-cell benchmarks: (i) Gong et al. (Nature 2025) PBMC scRNA-seq showing negative interferon ageing in circulating immune cells (z = −2.66 IFN-γ, −4.40 IFN-α), ruling out circulating-leukocyte carryover as the source of solid-organ interferon ageing; and (ii) HCATA (Commun. Biol. 2025) single-cell summaries showing negative mean host-defence NES (−0.43 tissue, −0.36 cell-type).

### Critique 3: Cross-Sectional Design, Postmortem Confounding, and Tissue Imbalance
- **Risk:** All 31 cohorts are cross-sectional (subject to survivor bias and unmeasured comorbidities), GTEx is postmortem (subject to ischaemia and death-circumstance variation), and GEO/GTEx cover different tissue panels (with GEO RNA-seq comprising 5 small cohorts, n = 150, where adjusted interferon scores are noisier).
- **Mitigation & Framing:** Matched-tissue analyses restricted to the 7 solid organs present in both consortia (13 GEO cohorts, n = 543; 10 GTEx tissues, n = 4,280) show clean convergence after PTPRC adjustment on all three regimes, and LOTO exclusions across all 11 solid-organ tissue groups confirm that no single tissue drives the primary findings.

---

## 3. Journal Compliance Checklist (Biology Letters)
- [x] Word count (body + legends) strictly <= 3,500 words (verified programmatically)
- [x] Abstract strictly <= 200 words (verified programmatically) + 6 keywords
- [x] Displays: exactly 3 figures (300 DPI) and 3 tables
- [x] Language: British English throughout; Vancouver numbered references (17 verified citations from literature_gap.md)
- [x] Required end-matter sections: Ethics, Data accessibility, Declaration of AI use, Authors' contributions, Conflict of interest, Funding
- [x] Standing identity rules: Jacob J. Rasmussen, Independent Researcher, Wisconsin, USA, ORCID: 0009-0009-7084-6523, Mr. in cover letter; zero forbidden terms
- [x] Word .docx contains continuous line numbering XML (<w:lnNumType w:countBy="1" w:restart="continuous"/>) and passes office validate
- [x] Companion PDF visually inspected via pdftoppm
