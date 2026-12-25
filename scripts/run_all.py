#!/usr/bin/env python3
"""End-to-end deterministic runner for Host-Defense Leukocyte-Infiltration Aging Audit.
Author: Jacob J. Rasmussen (Independent Researcher, Wisconsin, USA; ORCID: 0009-0009-7084-6523)
"""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.cohort_regression import main as run_reg
from src.meta_analysis import run_meta_analyses
from src.pathway_audit import run_pathway_audit
from src.qc_and_benchmarks import run_qc_and_benchmarks


def main():
    run_reg(ROOT / "results")
    run_meta_analyses(ROOT / "results")
    run_pathway_audit(ROOT / "results")
    run_qc_and_benchmarks(ROOT / "results")
    try:
        from src.figures import generate_all_figures
        generate_all_figures(ROOT / "results", ROOT / "figures")
    except ImportError as exc:
        print(f"[note] Skipping figures in this interpreter ({exc}); run src/figures.py with matplotlib installed.")


if __name__ == "__main__":
    main()
