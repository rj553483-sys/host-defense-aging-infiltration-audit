# Reproducibility Guide

**Author:** Jacob J. Rasmussen (Independent Researcher, Wisconsin, USA; ORCID: 0009-0009-7084-6523)

## Overview
This repository reproduces all sample-level leukocyte-infiltration-adjusted OLS regressions, DerSimonian-Laird random-effects meta-analyses, 1,000-permutation pathway enrichment audits, leave-one-tissue-out (LOTO) / leave-one-cohort-out (LOCO) stability analyses, annotation/coverage QC controls, 2025–2026 external atlas cross-checks, and publication figures for Royal Society *Biology Letters*.

## Reproduction Commands
```bash
# 1. Run end-to-end analysis pipeline
PYTHONPATH=. python scripts/run_all.py

# 2. Generate publication figures (requires matplotlib)
PYTHONPATH=. python src/figures.py

# 3. Verify SHA-256 checksums of all tracked outputs
python scripts/validate_manifest.py

# 4. Run full verification test suite
PYTHONPATH=. pytest -v
```

## Determinism
All 1,000-permutation pathway tests use fixed NumPy PCG64 seeds (`20261225`, `20261226`, `20261227`). Raw source cohorts are read strictly read-only from public NCBI GEO and GTEx v8/v10 archives.
