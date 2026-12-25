# Sample-level leukocyte adjustment separates parenchymal-intrinsic from infiltration-driven host-defence ageing across human solid organs

**Author:** Jacob J. Rasmussen  
**Affiliation:** Independent Researcher, Wisconsin, USA  
**ORCID:** 0009-0009-7084-6523  
**Correspondence:** rj553483@gmail.com  

**Target Journal:** *Biology Letters* (Royal Society)  
**Article Type:** Research Article  
**Subject Area:** Genomics / Immunology / Cellular Biology  

---

## Abstract

Bulk transcriptomic atlases identify interferon signalling, complement, and innate immunity as hallmarks of human organ ageing, yet bulk homogenates conflate parenchymal reprogramming with infiltrating leukocytes. Here, sample-level regressions adjusting for pan-leukocyte *PTPRC* (CD45) and a four-marker composite (*PTPRC*, *S100A8*, *S100A9*, *LYZ*) were fitted across 31 cohorts (6,697 samples), focusing on 28 non-blood solid-organ cohorts (5,927 samples; 15 GEO, 13 GTEx) and 14 host-defence pathways. Random-effects meta-analysis and 1,000-permutation testing separate bulk host-defence ageing into three regimes. First, interferon-γ (*z* = 13.89 to 7.10, 48.9% attenuation), interferon-α (10.32 to 5.81, 43.7%), inflammatory response (10.41 to 5.33, 48.8%), and IL-6/JAK/STAT3 (8.02 to 4.23, 47.2%) lose roughly half their bulk signal yet remain strongly positive (*q* = 0.0017). Second, antimicrobial humoral response strengthens under *PTPRC* adjustment (4.57 to 5.47, −19.8% attenuation, +19.8% stronger, *q* = 0.0017), whereas complement collapses (5.56 to 1.12, 79.9%, *q* = 0.2765). Third, innate immune system (+4.14 to −4.53), neutrophil degranulation (+3.93 to −4.20), and Toll-like receptor cascades (+1.24 to −3.32) invert sign, resolving living-GEO versus postmortem-GTEx disagreement.

**Keywords:** human ageing, inflammaging, leukocyte infiltration, host defence, bulk transcriptomics, cross-platform audit

---

## 1. Introduction

Multi-organ bulk transcriptomic syntheses establish immune and inflammatory activation as universal hallmarks of mammalian and human ageing [1,2]. Interferon-γ and interferon-α responses, cytokine cascades, complement factors, and broad innate-immune pathways rise consistently with age across human organs [1–4]. Mechanistic work links this sterile inflammatory drift—inflammaging—to derepression of LINE-1 and endogenous retroviruses in senescent cells, engaging cytosolic nucleic-acid sensors and sustaining interferon signalling [5–7]. Spatial and single-cell studies likewise implicate complement niches [8,9] alongside age-associated neutrophil and pattern-recognition receptor remodelling [10,11].

However, bulk solid-organ RNA homogenates pool parenchymal, stromal, endothelial, and haematopoietic cells. Because ageing tissues accumulate infiltrating leukocytes and remodel resident immune compartments [3,12–14], unadjusted bulk age slopes cannot distinguish intrinsic parenchymal transcriptional activation from an expanding *PTPRC*+ (CD45+) leukocyte fraction. This compositional ambiguity affects ageing-biomarker benchmarking [15] and complicates comparisons across living-biopsy cohorts in the Gene Expression Omnibus (GEO), postmortem donor tissues in the Genotype-Tissue Expression (GTEx) project, and single-cell atlases [12–14].

Pan-tissue comparisons also reveal an unresolved empirical split: interferon, inflammatory, and humoral antimicrobial programmes replicate across consortia, whereas neutrophil degranulation, defensin, and Toll-like receptor (TLR) signatures frequently diverge between living GEO cohorts and postmortem GTEx tissues [10,11,16,17]. Separately, cross-platform audits flag hundreds of sign-flipping ageing genes without testing whether they reflect biology or microarray probe-coverage and locus-annotation artefacts.

Here, I test whether sample-level leukocyte adjustment resolves these ambiguities across 31 adult human cohorts (6,697 samples), focusing on 28 non-blood solid-organ cohorts (*n* = 5,927) spanning 11 tissue groups. By contrasting unadjusted, pan-leukocyte (*PTPRC*)-adjusted, and four-marker composite-adjusted regressions alongside matched-tissue GEO-versus-GTEx stratification, leave-one-tissue-out (LOTO) perturbation, locus-annotation quality control (QC), and 2025–2026 bulk and single-cell benchmarks [1,12,13], I separate parenchymal-intrinsic from infiltration-driven host-defence ageing.

---

## 2. Methods

### (a) Cohorts, preprocessing, and stratification

Sample-level expression matrices and donor metadata were compiled for 31 adult human cohorts (6,697 samples): 17 GEO cohorts (606 samples; 12 microarray, 5 RNA-seq) and 14 GTEx v8 tissues (6,091 samples; RNA-seq). Three whole-blood cohorts (GSE237029, *n* = 9; GSE293163, *n* = 15; GTEx_v8_Whole_Blood, *n* = 746; total *n* = 770) were separated a priori from the 28 non-blood solid-organ cohorts (*n* = 5,927: 15 GEO solid cohorts, *n* = 582; 13 GTEx solid tissues, *n* = 5,345) spanning 11 tissue groups (adipose, artery, bone marrow HSC, brain, endothelial, heart left ventricle, kidney, liver, lung, skeletal muscle, and skin). Expression values were analysed on the log2 scale (log2[TPM + 1] for GTEx; log2 normalised intensities or log2[CPM + 1] for GEO) and collapsed to HGNC symbols. Thirty of 31 cohorts (all 14 GTEx tissues and 16 of 17 GEO cohorts; 27 of 28 solid-organ cohorts) contained all four leukocyte markers (*PTPRC*, *S100A8*, *S100A9*, and *LYZ*); one small GEO RNA-seq cohort (GSE214476, *n* = 12) lacked detectable expression of all four markers and contributed only to unadjusted models.

Base covariates reflected available donor metadata per cohort: all 14 GTEx v8 tissues adjusted for donor sex and ischaemic time (SMTSISCH, median-imputed when missing; unadjusted *df* 49–792, adjusted *df* 48–791). Among the 17 GEO cohorts, 8 included sex covariates (GSE11882, GSE53890, GSE107037, GSE133815, GSE96750, GSE106940, GSE38718, plus GSE67098 adjusting for sex and sun exposure), whereas 9 lacked usable sex variation or metadata and were fitted with age alone (GEO unadjusted *df* 7–96; adjusted *df* 6–95 across 16 marker-bearing cohorts; solid-organ *df* 10–792 unadjusted and 11–791 adjusted; electronic supplementary material, table S1). Matched-tissue solid-organ strata restricted to the seven solid organs present in both consortia (adipose, brain, heart left ventricle, liver, lung, skeletal muscle, skin), yielding 13 matched GEO cohorts (*n* = 543) and 10 matched GTEx tissues (*n* = 4,280).

### (b) Sample-level leukocyte-adjusted regressions and meta-analysis

Within each cohort *j*, three vectorised ordinary least-squares (OLS) models were fitted per gene *g*:

1. **Unadjusted:** $y_{ig} = \beta_0 + \beta_{\mathrm{age}}\,\mathrm{Age}_i + \boldsymbol{\gamma}^{\top}\mathbf{X}_i + \varepsilon_{ig}$ (base covariates $\mathbf{X}_i$: sex where available, plus ischaemic time in GTEx and sun exposure in GSE67098).
2. **Pan-leukocyte (*PTPRC*)-adjusted:** $y_{ig} = \beta_0 + \beta_{\mathrm{age}}\,\mathrm{Age}_i + \boldsymbol{\gamma}^{\top}\mathbf{X}_i + \delta\,\mathrm{PTPRC}_i + \varepsilon_{ig}$.
3. **Composite leukocyte-adjusted (ImmuneIndex):** $y_{ig} = \beta_0 + \beta_{\mathrm{age}}\,\mathrm{Age}_i + \boldsymbol{\gamma}^{\top}\mathbf{X}_i + \delta\,\mathrm{ImmuneIndex}_i + \varepsilon_{ig}$, where $\mathrm{ImmuneIndex}_i$ is the mean of within-cohort *z*-standardised *PTPRC*, *S100A8*, *S100A9*, and *LYZ*.

Per-cohort age *t*-statistics and residual degrees of freedom (*df*) were converted to partial correlation $r = t/\sqrt{t^{2} + \mathrm{df}}$, Fisher's $z = \operatorname{arctanh}(r)$, and variance $v = 1/(\mathrm{df} - 1)$. Genes present in ≥10 solid-organ cohorts (21,648 genes in solid28; 22,747 in all31) were pooled via DerSimonian–Laird random-effects meta-analysis with Benjamini–Hochberg (BH) false-discovery-rate *q*-values.

### (c) Pathway enrichment, permutations, and sensitivity controls

Fourteen curated host-defence pathways from MSigDB Hallmark (2020), GO Biological Process (2023), and Reactome (2022) were grouped a priori into Family A (interferon/cytokine inflammation: 4), Family B (complement/antimicrobial effectors: 4), and Family C (myeloid/TLR/split innate programmes: 6). Pathway enrichment was quantified via two-sided normal-approximation Mann–Whitney *U* rank-*z* scores over gene-level meta-*z* vectors, with empirical significance $p = (1 + \mathrm{count})/(1 + B)$ under $B$ = 1,000 gene-label permutations per model and BH correction across all 14 pathways. Because the minimum attainable empirical *p*-value is 1/1,001 ($\approx 0.0010$), pathways tied at this permutation floor share identical BH *q*-values $q = (m/k)p$ across $m = 14$ pathways ($q = 0.0016$ for $k = 9$ tied unadjusted pathways, $q = 0.0017$ for $k = 8$ tied +*PTPRC* pathways, and $q = 0.0020$ for $k = 7$ tied +ImmuneIndex pathways). Attenuation (%) is defined as $100 \times (1 - z_{\mathrm{adj}}/z_{\mathrm{unadj}})$: positive values denote signal reduction, values >100% denote sign inversion, and negative values denote strengthening (e.g. −19.8% attenuation equals +19.8% stronger rank-*z*).

Five prespecified controls were evaluated: (i) matched-tissue living-GEO (*n* = 543) versus postmortem-GTEx (*n* = 4,280) and platform strata (12 GEO microarrays, *n* = 456; 5 GEO RNA-seq, *n* = 150); (ii) 11-tissue LOTO perturbation; (iii) marker-excluded scoring removing *PTPRC*, *S100A8*, *S100A9*, and *LYZ* from all pathway sets; (iv) GTEx v10 tissue-reassignment sensitivity excluding any sample reassigned between GTEx v8 and v10; and (v) annotation QC of 203 previously flagged GEO-versus-GTEx sign-flipping genes plus restriction to 15,889 multi-platform NCBI protein-coding genes. External validation compared pathway and gene-level meta-*z* vectors against Tyshkovskiy et al. (*Nature* 2026) [1], Gong et al. (*Nature* 2025) PBMC scRNA-seq [12], and HCATA (*Communications Biology* 2025) [13].

---

## 3. Results

### (a) Leukocyte adjustment separates host-defence ageing into three regimes

Across the 28 solid-organ cohorts (*n* = 5,927; 21,648 genes), unadjusted regressions reproduced the canonical inflammaging hierarchy: 11 of 14 pathways showed positive ageing enrichment (permutation BH *q* ≤ 0.0089; Table 1, Figure 1). Sample-level *PTPRC* adjustment cleanly partitioned these pathways into three regimes.

**Regime 1: Partially attenuated parenchymal-intrinsic interferon and cytokine core.** All four Family A pathways lost 43.7%–48.9% of bulk rank-*z* under *PTPRC* adjustment yet remained strongly positive (*q* = 0.0017): IFN-γ (*z* = 13.89 to 7.10, 48.9% attenuation; 38 up vs. 7 down at gene-level BH *q* ≤ 0.05, led by *CDKN1A* [*z* = 7.57], *FAS* [5.46], *IL4R* [5.33], and *CD69* [4.84]), IFN-α (10.32 to 5.81, 43.7%; 21 up vs. 1 down), inflammatory response (10.41 to 5.33, 48.8%; 20 up vs. 18 down), and IL-6/JAK/STAT3 signalling (8.02 to 4.23, 47.2%; 10 up vs. 7 down). Composite ImmuneIndex adjustment yielded milder attenuation (24.1%–30.8%; *z* = 5.55–10.23, all *q* = 0.0020).

**Regime 2: Infiltration-independent antimicrobial humoral core versus collapsing complement.** Antimicrobial humoral response (GO:0019730, 88 genes) strengthened under *PTPRC* adjustment (*z* = 4.57 to 5.47, −19.8% attenuation, i.e. +19.8% stronger, *q* = 0.0017; 8 up vs. 1 down, led by *HLA-E* [*z* = 5.11], *CXCL9* [4.44], *PGLYRP4* [3.29], *DEFB1* [3.12], and *LEAP2* [2.98], with only myeloid-associated *LYZ* inverting to −4.12). Defence response to bacterium (GO:0042742, 165 genes; 6.27 to 5.06, 19.3%, *q* = 0.0017) and antimicrobial peptides (R-HSA-6803157, 55 genes; 2.62 to 2.44, 6.9%, *q* = 0.0168) likewise persisted. Conversely, Hallmark complement (200 genes) lost 79.9% of its signal and collapsed to null (*z* = 5.56 to 1.12, *q* = 0.2765; shifting from 36 up / 12 down to 20 up / 37 down), although selected stress genes (*MAFF* [6.13], *CP* [5.48], *SERPINE1* [4.77]) stayed positive.

**Regime 3: Complete collapse and sign inversion of myeloid and TLR programmes.** Innate immune system (R-HSA-168249, 962 genes; *z* = +4.14, *q* = 0.0016) and neutrophil degranulation (R-HSA-6798695, 453 genes; +3.93, *q* = 0.0016) inverted to strongly *negative* ageing enrichment after *PTPRC* adjustment (*z* = −4.53 and −4.20; 209.3% and 207.0% attenuation, *q* = 0.0017). Neutrophil degranulation shifted from 53 up / 31 down to 11 up / 92 down, with metabolic/trafficking genes (*IDH1* [−5.86], *TSPAN14* [−3.96], *RAB10* [−3.76], *SNAP29* [−3.72]) declining while MHC class I genes (*HLA-C* [5.97], *HLA-B* [3.52], *B2M* [3.01]) stayed elevated. Toll-like receptor cascades (R-HSA-168898, 159 genes) inverted from null (+1.24, *q* = 0.2488) to significantly negative (−3.32, *q* = 0.0031; 5 up / 43 down). Inflammasomes collapsed to null (2.59 to 1.26, *q* = 0.2483); NLR signalling and defensins stayed non-significant. ImmuneIndex similarly pushed innate immune system (−0.81), neutrophil degranulation (−1.38), and TLR cascades (−1.49) below zero (all *q* ≥ 0.1902). Whole-blood cohorts (*n* = 770) showed the opposite pattern—*PTPRC* adjustment slightly *increased* myeloid and interferon scores (e.g., neutrophil degranulation +1.80 to +2.96; Table 1)—confirming specificity to solid-organ infiltration.

### (b) Matched-tissue GEO versus GTEx convergence and sensitivity controls

Across the seven matched solid organs (13 GEO cohorts, *n* = 543; 10 GTEx tissues, *n* = 4,280), unadjusted models reproduced the apparent living-biopsy versus postmortem split (Table 2, Figure 2a): neutrophil degranulation (*z* = +3.16 GEO vs. +0.90 GTEx) and innate immune system (+3.74 vs. +1.03) appeared elevated in GEO but flat in GTEx. After *PTPRC* adjustment, both consortia converged onto negative enrichment for neutrophil degranulation (GEO −4.46, GTEx −3.31), innate immune system (−4.10, −3.66), and TLR cascades (−3.75, −1.26), while retaining positive IFN-γ (+3.35, +8.79), inflammatory response (+3.99, +5.50), defence response to bacterium (+3.66, +4.94), and antimicrobial humoral response (+2.51, +4.57). Complement collapsed in both (+0.08, +1.30). Within the five small GEO RNA-seq cohorts (*n* = 150), adjusted interferon scores were noisier (IFN-γ +1.52, IFN-α −1.50), but myeloid/TLR inversions persisted strongly (−3.85, −4.30, −3.69).

Leave-one-tissue-out (LOTO) perturbation across all 11 tissue groups confirmed that no single organ drove these regimes (Table 1, Figure 2b): under *PTPRC* adjustment, IFN-γ (+2.88 to +7.91), IFN-α (+2.45 to +6.49), and antimicrobial humoral response (+2.83 to +5.56) stayed positive in every drop, while innate immune system (−9.51 to −3.39), neutrophil degranulation (−8.62 to −2.94), and TLR cascades (−5.24 to −2.95) stayed negative in all 11 drops. Removing all four covariate markers (*PTPRC*, *S100A8*, *S100A9*, *LYZ*) from pathway sets shifted *PTPRC*-adjusted *z*-scores by ≤0.27 (≤0.48 for ImmuneIndex), yielding virtually identical values across regimes (IFN-γ 7.10, complement 1.13, antimicrobial humoral response 5.72, innate immune system −4.49, neutrophil degranulation −4.14, TLR cascades −3.36; Table 2). Excluding the 2 GTEx v8 samples reassigned in GTEx v10 (out of 6,091: 1 Lung, 1 Brain Cortex) shifted *PTPRC*-adjusted *z*-scores by ≤0.07.

### (c) Annotation QC and 2025–2026 external atlas cross-check

Auditing the 203 previously flagged GEO-versus-GTEx sign-flipping genes showed that nearly all reflect coverage and annotation artefacts (Table 3, Figure 3a): 201/203 (99.0%) were nominal (*p* ≤ 0.05) in GTEx alone (only 2/203, 1.0%, in both consortia), 157 (77.3%) were absent from all 12 GEO microarrays, 108 (53.2%) had unmapped clone names (RP11-, AC0, CTD-), and only 45 (22.2%) were NCBI protein-coding. Restricting pathway scoring to the 15,889 multi-platform NCBI protein-coding genes preserved the direction of all three regimes while moderating the magnitude of myeloid sign inversion and complement collapse (Table 2): IFN-γ (+15.03 to +8.72, 42.0% attenuation), IFN-α (+11.05 to +6.84, 38.1%), and antimicrobial humoral response (+5.23 to +6.52, −24.6% attenuation, i.e. +24.6% stronger) remained strongly positive; complement attenuated by 59.5% (+7.03 to +2.85) rather than collapsing fully to null; and innate immune system (*n* = 933; +7.39 to −0.66, 109.0%), neutrophil degranulation (*n* = 439; +6.29 to −1.30, 120.6%), and TLR cascades (*n* = 157; +2.68 to −1.71, 163.9%) still crossed zero to negative enrichment, albeit with milder negative magnitudes than in the full 21,648-gene universe.

External 2025–2026 human atlases corroborated this decomposition (Table 3, Figure 3b). Solid-organ meta-*z* scores correlated positively with Tyshkovskiy et al.'s (*Nature* 2026) unadjusted bulk ageing atlas across 8,172 shared genes (Spearman *ρ* = 0.240 unadjusted, $p = 4.16 \times 10^{-107}$; *ρ* = 0.229 *PTPRC*-adjusted). Crucially, Tyshkovskiy et al.'s bulk table showed positive innate immune (+2.84), neutrophil degranulation (+2.83), and TLR (+2.19) enrichment—matching our *unadjusted* bulk scores before *PTPRC* inversion—and replicated 293 of 3,252 upregulated genes unadjusted versus 158 after *PTPRC* adjustment. In Gong et al.'s (*Nature* 2025) PBMC scRNA-seq atlas (10,839 shared genes), genome-wide correlation was near zero (*ρ* = −0.030 unadjusted, −0.004 *PTPRC*-adjusted), and circulating immune cells showed *negative* ageing enrichment for IFN-γ (−2.66), IFN-α (−4.40), and inflammatory response (−1.21)—opposing our positive solid-organ *PTPRC*-adjusted interferon signal. Similarly, HCATA (*Communications Biology* 2025) single-cell host-defence summaries showed negative mean NES across tissue-level (36 terms, mean −0.43) and cell-type-level (30 terms, mean −0.36) comparisons.

---

## 4. Discussion

Bulk solid-organ inflammaging is not a monolithic host-defence activation, but three separable components: (i) a parenchymal-intrinsic interferon and cytokine programme surviving pan-leukocyte adjustment at roughly half its bulk magnitude; (ii) an infiltration-independent antimicrobial humoral programme (GO:0019730: *HLA-E*, *CXCL9*, *PGLYRP4*, *DEFB1*, *LEAP2*) that strengthens when leukocyte variance is removed; and (iii) an infiltration-driven elevation of complement, neutrophil degranulation, broad innate immunity, and TLR cascades that collapses or inverts once *PTPRC* abundance is held constant.

This partitioning clarifies two puzzles in human ageing genomics. First, it explains why unadjusted bulk atlases such as Tyshkovskiy et al. [1] recover broad myeloid and TLR upregulation while single-cell atlases [12–14] report cell-type-restricted or declining innate-immune signatures: in bulk homogenates, expanding leukocyte infiltration masks a neutral or declining per-cell myeloid/TLR trajectory. Second, it resolves living-GEO versus postmortem-GTEx divergence: unadjusted GEO and GTEx solid organs disagreed on neutrophil degranulation (+3.16 vs. +0.90) because leukocyte composition differed across cohorts, whereas *PTPRC* adjustment brought both consortia into directional agreement (−4.46 vs. −3.31). Meanwhile, 99.0% of previously flagged gene-level sign flips reflected asymmetric GTEx-only detection of microarray-absent clone loci rather than biological discordance.

Three methodological caveats merit candid attention. First, *PTPRC* and the four-marker ImmuneIndex yielded systematically different attenuation magnitudes: *PTPRC* attenuated interferon (43.7%–48.9% vs. 24.1%–30.8%) and myeloid/TLR pathways (*z* = −4.53 to −3.32 vs. −1.49 to −0.81) more strongly, whereas ImmuneIndex modestly attenuated antimicrobial humoral response (+12.7%) where *PTPRC* strengthened it (−19.8% attenuation, i.e. +19.8% stronger). This reflects compartment biology: *PTPRC* tracks pan-leukocyte infiltration across lymphoid and myeloid lineages, whereas *S100A8*, *S100A9*, and *LYZ* are co-expressed by epithelial and mucosal barrier cells alongside myeloid cells, causing ImmuneIndex to partially absorb epithelial antimicrobial variance while under-adjusting lymphoid infiltration. Excluding all four markers shifted *PTPRC*-adjusted *z*-scores by ≤0.27 (≤0.48 for ImmuneIndex), ruling out marker circularity. Second, conditioning bulk OLS on an endogenous transcript (*PTPRC*) carries overadjustment and collider risks: if parenchymal ageing actively recruits *PTPRC*+ leukocytes via chemokines (*CXCL9*, *CCL5*), adjusting for *PTPRC* can absorb downstream mediator effects or induce negative slopes among myeloid genes whose per-cell expression declines relative to *PTPRC*. In addition, the five GEO RNA-seq cohorts (*n* = 150) had limited statistical power and higher sampling variance for interferon pathways. Bulk regression therefore cannot replace single-cell or spatial validation, making independent corroboration from Gong et al. [12] and HCATA [13] essential. Third, all 31 cohorts are cross-sectional and subject to survivor bias, postmortem interval and ischaemia confounding in GTEx (partially controlled via SMTSISCH but not fully eliminable), and biopsy-timing or batch heterogeneity in living GEO cohorts, though 11-tissue LOTO stability and matched GEO/GTEx convergence argue against single-tissue or postmortem-only artefacts.

Bulk-tissue ageing studies and transcriptomic clocks should therefore report leukocyte-adjusted models alongside unadjusted age slopes to avoid mistaking immune-cell accumulation for intrinsic myeloid activation while overlooking infiltration-independent humoral antimicrobial ageing.

---

## Tables

### Table 1. Primary host-defence pathway ageing and leukocyte-adjustment attenuation across 28 non-blood human solid-organ cohorts (*n* = 5,927)

| Family | Pathway (*n* genes) | Unadj. *z* (*q*) | +*PTPRC* *z* (*q*) | *PTPRC* atten. (%) | +Comp. *z* (*q*) | Comp. atten. (%) | Blood-3 +*PTPRC* *z* | LOTO +*PTPRC* range |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| A: IFN/Inflamm. | IFN-γ Response (198) | 13.89 (0.0016) | 7.10 (0.0017) | 48.9 | 10.23 (0.0020) | 26.3 | 5.57 | [2.88, 7.91] |
| A: IFN/Inflamm. | IFN-α Response (95) | 10.32 (0.0016) | 5.81 (0.0017) | 43.7 | 7.84 (0.0020) | 24.1 | 1.66 | [2.45, 6.49] |
| A: IFN/Inflamm. | Inflammatory Response (199) | 10.41 (0.0016) | 5.33 (0.0017) | 48.8 | 7.54 (0.0020) | 27.5 | 7.96 | [1.00, 6.01] |
| A: IFN/Inflamm. | IL-6/JAK/STAT3 Signalling (87) | 8.02 (0.0016) | 4.23 (0.0017) | 47.2 | 5.55 (0.0020) | 30.8 | 4.78 | [0.06, 5.10] |
| B: Comp./Antimic. | Complement (200) | 5.56 (0.0016) | 1.12 (0.2765) | 79.9 | 3.19 (0.0020) | 42.6 | 5.51 | [−1.48, 1.61] |
| B: Comp./Antimic. | Defence Resp. to Bacterium (165) | 6.27 (0.0016) | 5.06 (0.0017) | 19.3 | 4.49 (0.0020) | 28.4 | 4.00 | [0.45, 5.34] |
| B: Comp./Antimic. | Antimicrobial Humoral Resp. (88) | 4.57 (0.0016) | 5.47 (0.0017) | −19.8 | 3.99 (0.0020) | 12.7 | 5.00 | [2.83, 5.56] |
| B: Comp./Antimic. | Antimicrobial Peptides (55) | 2.62 (0.0070) | 2.44 (0.0168) | 6.9 | 1.74 (0.1119) | 33.8 | 3.53 | [0.27, 2.93] |
| C: Myeloid/TLR | Innate Immune System (962) | 4.14 (0.0016) | −4.53 (0.0017) | 209.3 | −0.81 (0.4605) | 119.5 | 3.80 | [−9.51, −3.39] |
| C: Myeloid/TLR | Neutrophil Degranulation (453) | 3.93 (0.0016) | −4.20 (0.0017) | 207.0 | −1.38 (0.2005) | 135.1 | 2.96 | [−8.62, −2.94] |
| C: Myeloid/TLR | Inflammasomes (21) | 2.59 (0.0089) | 1.26 (0.2483) | 51.5 | 1.83 (0.1014) | 29.4 | 2.32 | [0.35, 1.39] |
| C: Myeloid/TLR | NLR Signalling Pathways (53) | 1.59 (0.1189) | −0.77 (0.4386) | 148.1 | 0.48 (0.6064) | 69.7 | 2.12 | [−1.53, −0.46] |
| C: Myeloid/TLR | Toll-like Receptor Cascades (159) | 1.24 (0.2488) | −3.32 (0.0031) | 367.7 | −1.49 (0.1902) | 220.0 | 0.39 | [−5.24, −2.95] |
| C: Myeloid/TLR | Defensins (18) | 1.20 (0.2488) | 1.35 (0.2301) | −12.7 | 1.41 (0.2005) | −18.0 | 1.76 | [0.14, 1.44] |

*Table 1 legend.* Mann–Whitney rank-*z* and 1,000-permutation BH *q*-values across 28 solid-organ cohorts (*n* = 5,927; 21,648 genes). +*PTPRC*: pan-leukocyte adjusted; +Comp.: four-marker ImmuneIndex adjusted. Attenuation (%) = $100 \times (1 - z_{\mathrm{adj}}/z_{\mathrm{unadj}})$; >100% indicates sign inversion; negative indicates strengthening (e.g. −19.8% = +19.8% stronger). Blood-3: whole blood (*n* = 770). LOTO: 11-tissue exclusion range.

---

### Table 2. Matched-tissue living-GEO versus postmortem-GTEx strata and sensitivity controls

| Pathway | Matched GEO unadj. (*n*=543) | Matched GTEx unadj. (*n*=4,280) | Matched GEO +*PTPRC* | Matched GTEx +*PTPRC* | Solid-28 +*PTPRC* no-markers | Solid-28 +*PTPRC* GTEx v10 | Protein-coding unadj. → +*PTPRC* |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| IFN-γ Response | 11.70 | 11.57 | 3.35 | 8.79 | 7.10 | 7.16 | 15.03 → 8.72 |
| IFN-α Response | 6.97 | 9.34 | 0.00 | 7.63 | 5.81 | 5.87 | 11.05 → 6.84 |
| Inflammatory Response | 9.83 | 8.23 | 3.99 | 5.50 | 5.33 | 5.37 | 11.84 → 7.14 |
| Complement | 5.41 | 3.65 | 0.08 | 1.30 | 1.13 | 1.15 | 7.03 → 2.85 |
| Defence Resp. to Bacterium | 5.41 | 6.43 | 3.66 | 4.94 | 5.22 | 5.11 | 7.37 → 6.61 |
| Antimicrobial Humoral Resp. | 2.66 | 4.67 | 2.51 | 4.57 | 5.72 | 5.50 | 5.23 → 6.52 |
| Antimicrobial Peptides | 1.84 | 2.38 | 2.24 | 1.10 | 2.71 | 2.47 | 3.56 → 3.51 |
| Innate Immune System | 3.74 | 1.03 | −4.10 | −3.66 | −4.49 | −4.45 | 7.39 → −0.66 |
| Neutrophil Degranulation | 3.16 | 0.90 | −4.46 | −3.31 | −4.14 | −4.15 | 6.29 → −1.30 |
| Toll-like Receptor Cascades | 0.78 | 0.56 | −3.75 | −1.26 | −3.36 | −3.31 | 2.68 → −1.71 |

*Table 2 legend.* Seven solid organs shared by both consortia (13 GEO, *n* = 543; 10 GTEx, *n* = 4,280). No-markers: four leukocyte covariates removed before scoring (max $|\Delta z| = 0.27$). GTEx v10: 2/6,091 reassigned samples excluded (max $|\Delta z| = 0.07$). Protein-coding: 15,889 multi-platform NCBI protein-coding genes.

---

### Table 3. Annotation QC of cross-platform discordant genes and 2025–2026 external atlas cross-check

| Audit category | Metric / Pathway | Value | Context / Detail |
| :--- | :--- | :---: | :--- |
| Annotation QC | GEO-vs-GTEx sign-flipping genes | 203 | Previously flagged cross-platform opposite-sign significant genes |
| Annotation QC | GTEx-only nominal (*p* ≤ 0.05) | 201 (99.0%) | Only 2/203 (1.0%) nominal in both GEO and GTEx |
| Annotation QC | Absent from all 12 GEO microarrays | 157 (77.3%) | Platform-coverage gap driving asymmetric detection |
| Annotation QC | Unmapped clone-style locus names | 108 (53.2%) | RP11-, AC0, CTD- loci |
| Annotation QC | NCBI protein-coding genes | 45 (22.2%) | Multi-platform protein-coding universe: 15,889 genes |
| Tyshkovskiy 2026 (Bulk) | Gene Spearman *ρ* (unadj. / +*PTPRC*) | 0.240 / 0.229 | *n* = 8,172 shared genes ($p = 4.16 \times 10^{-107}$ / $6.69 \times 10^{-98}$) |
| Tyshkovskiy 2026 (Bulk) | Replicated up genes (unadj. → +*PTPRC*) | 293 → 158 | Out of 3,252 Tyshkovskiy upregulated genes (+Comp.: 245) |
| Tyshkovskiy 2026 (Bulk) | Myeloid/TLR rank-*z* (Innate / Neut. / TLR) | +2.84 / +2.83 / +2.19 | Matches unadjusted bulk before *PTPRC* sign inversion |
| Gong 2025 (PBMC scRNA) | Gene Spearman *ρ* (unadj. / +*PTPRC*) | −0.030 / −0.004 | *n* = 10,839 shared genes ($p = 2.08 \times 10^{-3}$ / $0.664$) |
| Gong 2025 (PBMC scRNA) | IFN-γ / IFN-α / Inflamm. rank-*z* | −2.66 / −4.40 / −1.21 | Opposite sign to solid-organ +*PTPRC* IFN ageing |
| HCATA 2025 (scRNA) | Host-defence terms (tissue / cell-type) | 36 / 30 | Mean NES = −0.43 (tissue) and −0.36 (cell-type) |

*Table 3 legend.* Cross-platform annotation QC on 203 GEO-versus-GTEx opposite-sign genes and benchmarking against Tyshkovskiy et al. [1], Gong et al. [12], and HCATA [13].

---

## Figure Legends

**Figure 1.** Sample-level leukocyte adjustment separates parenchymal-intrinsic from infiltration-driven host-defence ageing across 28 human solid-organ cohorts (*n* = 5,927). Mann–Whitney rank-*z* across 14 pathways in Families A–C under unadjusted (blue circles), ImmuneIndex-adjusted (amber squares), and *PTPRC*-adjusted (orange diamonds) OLS models. Filled symbols: 1,000-permutation BH *q* ≤ 0.05; open: *q* > 0.05; band: $|z| \le 1.96$; right labels: *PTPRC* attenuation (negative values denote strengthening).

**Figure 2.** Consortium convergence and tissue-drop stability. (*a*) Pathway rank-*z* across matched solid-organ living GEO (13 cohorts, *n* = 543) and postmortem GTEx (10 tissues, *n* = 4,280) before and after *PTPRC* adjustment, plus platform strata. (*b*) Leave-one-tissue-out (LOTO) range across 11 solid-organ tissue groups under *PTPRC* adjustment (points: full 28-cohort *z*; right labels: gene-level BH *q* ≤ 0.05 up/down counts).

**Figure 3.** Annotation QC and 2025–2026 atlas cross-check. (*a*) Breakdown of 203 GEO-versus-GTEx sign-flipping genes by GTEx-only nominal status, microarray absence, clone names, protein-coding status, and joint significance. (*b*) Pathway rank-*z* comparing solid-organ unadjusted and *PTPRC*-adjusted models against Tyshkovskiy et al. [1] bulk ageing and Gong et al. [12] PBMC scRNA-seq.

---

## End Matter

**Ethics.** Secondary computational analysis of de-identified public GEO and GTEx human transcriptomes; no new human or animal subjects were recruited, and ethical approval was not required.

**Data accessibility.** Source data are publicly available via NCBI GEO (GSE11882, GSE53890, GSE107037, GSE133815, GSE32719, GSE67098, GSE18876, GSE96750, GSE106940, GSE152738, GSE237029, GSE38718, GSE165192, GSE175495, GSE214476, GSE263566, GSE293163) and the GTEx Portal (v8 expression matrix; v10 tissue-reassignment table). Analysis code, derived tables, automated tests, and the 14-file SHA-256 manifest are openly archived on GitHub at https://github.com/rj553483-sys/host-defense-aging-infiltration-audit (release v1.0.3) and on Zenodo under the concept DOI https://doi.org/10.5281/zenodo.25632262 (all versions) and the version 1.0.3 DOI https://doi.org/10.5281/zenodo.25635432 (MIT licence for code; CC BY 4.0 for tables and figures).

**Declaration of AI use.** AI-assisted coding and editorial tools assisted with Python pipeline drafting, verification scripting, and language editing. All study design, statistical verification against primary outputs, interpretation, and final responsibility rest solely with the author.

**Authors' contributions.** J.J.R.: conceptualisation, data curation, formal analysis, methodology, software, validation, visualisation, writing—original draft, writing—review and editing.

**Conflict of interest declaration.** The author declares no competing interests.

**Funding.** This research received no specific grant from any funding agency in the public, commercial, or not-for-profit sectors.

---

## References

1. Tyshkovskiy A, Kholdina D, Davitadze M, et al. 2026 Universal transcriptomic hallmarks of mammalian ageing and mortality. *Nature* **654**, 173–188. (doi:10.1038/s41586-026-10542-3)
2. Arif M, Lehoczki A, Haskó G, Lohoff FW, Ungvari Z, Pacher P. 2025 Global and tissue-specific transcriptomic dysregulation in human aging: Pathways and predictive biomarkers. *GeroScience* **47**, 5917–5936. (doi:10.1007/s11357-025-01672-z)
3. Jang IH, Niedernhofer LJ, Robbins PD, Camell CD. 2026 The ageing immune system as a driver of systemic ageing. *Nat. Rev. Immunol.* **26**, 489–506. (doi:10.1038/s41577-026-01269-3)
4. Wrona MV, Ghosh R, Coll K, Chun C, Yousefzadeh MJ. 2024 The 3 I's of immunity and aging: immunosenescence, inflammaging, and immune resilience. *Front. Aging* **5**, 1490302. (doi:10.3389/fragi.2024.1490302)
5. De Cecco M, Ito T, Petrashen AP, et al. 2019 L1 drives IFN in senescent cells and promotes age-associated inflammation. *Nature* **566**, 73–78. (doi:10.1038/s41586-018-0784-9)
6. Mao J, Zhang Q, Zhuang Y, et al. 2024 Reactivation of senescence-associated endogenous retroviruses by ATF3 drives interferon signaling in aging. *Nat. Aging* **4**, 1794–1812. (doi:10.1038/s43587-024-00745-6)
7. Rasa SMM, Annunziata F, Krepelova A, et al. 2022 Inflammaging is driven by upregulation of innate immune receptors and systemic interferon signaling and is ameliorated by dietary restriction. *Cell Rep.* **39**, 111017. (doi:10.1016/j.celrep.2022.111017)
8. Zhang F, Li R, Liu Y, et al. 2025 Integrative cross-tissue analysis unveils complement-immunoglobulin augmentation and dysbiosis-related fatty acid metabolic remodeling during mammalian aging. *iMeta* **4**, e70027. (doi:10.1002/imt2.70027)
9. Kern F, Wagner V, Wahl V, et al. 2026 Spatiotemporal transcriptomic niches of complement pathway and serine protease inhibitor activation in aging and infection. *Genome Biol.* **27**, 402. (doi:10.1186/s13059-026-04385-4)
10. Abdullah GA, Akpan A, Phelan MM, Wright HL. 2025 The complex role of neutrophils in healthy aging, inflammaging, and frailty. *J. Leukoc. Biol.* **117**, qiaf117. (doi:10.1093/jleuko/qiaf117)
11. Wang Y, Chang T, Fu Y, et al. 2026 Single-Cell Mapping Identifies Aging-Associated Neutrophil Remodeling Across Multiple Organs. *Aging Cell* **25**, e70735. (doi:10.1111/acel.70735)
12. Gong Q, Sharma M, Glass MC, et al. 2025 Multi-omic profiling reveals age-related immune dynamics in healthy adults. *Nature* **648**, 696–706. (doi:10.1038/s41586-025-09686-5)
13. Bartz J, Ma X, Zhang L, Dong X. 2025 Human Cell Aging Transcriptome Atlas (HCATA): a single-cell atlas of age-associated transcriptomic alterations across human tissues. *Commun. Biol.* **8**, 1450. (doi:10.1038/s42003-025-08845-8)
14. Wells SB, Rainbow DB, Mark M, et al. 2025 Multimodal profiling reveals tissue-directed signatures of human immune cells altered with age. *Nat. Immunol.* **26**, 1612–1625. (doi:10.1038/s41590-025-02241-4)
15. Ying K, Paulson S, Eames A, et al. 2025 A unified framework for systematic curation and evaluation of aging biomarkers. *Nat. Aging* **5**, 2323–2339. (doi:10.1038/s43587-025-00987-y)
16. Shimizu Y, Nakamura K, Kikuchi M, et al. 2022 Lower human defensin 5 in elderly people compared to middle-aged is associated with differences in the intestinal microbiota composition: the DOSANCO Health Study. *GeroScience* **44**, 997–1009. (doi:10.1007/s11357-021-00398-y)
17. Kim HJ, Kim H, Lee JH, Hwangbo C. 2023 Toll-like receptor 4 (TLR4): new insight immune and aging. *Immun. Ageing* **20**, 67. (doi:10.1186/s12979-023-00383-3)
