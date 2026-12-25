#!/usr/bin/env python3
"""Generate or verify SHA-256 manifest for all primary result tables and figures.
Author: Jacob J. Rasmussen (Independent Researcher, Wisconsin, USA; ORCID: 0009-0009-7084-6523)
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
MANIFEST_PATH = ROOT / "results" / "manifest.json"

TRACKED_FILES = [
    "results/cohort_regression_summary.json",
    "results/table1_pathway_attenuation.csv",
    "results/table2_cohort_tissue_strata.csv",
    "results/table3_qc_and_external_validation.csv",
    "results/loto_stability_solid28.csv",
    "results/loco_stability_solid28.csv",
    "results/gene_level_decomposition.csv",
    "results/qc_protein_coding_sensitivity.csv",
    "results/benchmark_pathway_crosscheck.csv",
    "results/meta/meta_solid28.csv",
    "results/meta/meta_all31.csv",
    "figures/fig1_infiltration_attenuation.png",
    "figures/fig2_tissue_and_consortium_stability.png",
    "figures/fig3_qc_and_2026_benchmark.png",
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def build_manifest() -> dict:
    entries = {}
    for rel in TRACKED_FILES:
        p = ROOT / rel
        if not p.exists():
            raise FileNotFoundError(f"Missing tracked output: {p}")
        entries[rel] = {"sha256": sha256_file(p), "bytes": p.stat().st_size}
    return {"schema_version": "1.0", "author": "Jacob J. Rasmussen", "orcid": "0009-0009-7084-6523", "files": entries}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true", help="Write results/manifest.json")
    args = ap.parse_args()

    if args.write:
        m = build_manifest()
        MANIFEST_PATH.write_text(json.dumps(m, indent=2) + "\n", encoding="utf-8")
        print(f"Wrote {MANIFEST_PATH} ({len(m['files'])} tracked files)")
        return

    if not MANIFEST_PATH.exists():
        print(f"ERROR: {MANIFEST_PATH} does not exist. Run with --write first.", file=sys.stderr)
        sys.exit(1)

    expected = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))["files"]
    errors = 0
    for rel, meta in expected.items():
        p = ROOT / rel
        if not p.exists():
            print(f"MISSING: {rel}")
            errors += 1
            continue
        actual = sha256_file(p)
        if actual != meta["sha256"]:
            print(f"MISMATCH: {rel} expected={meta['sha256'][:12]} actual={actual[:12]}")
            errors += 1
    if errors:
        sys.exit(1)
    print(f"PASS: All {len(expected)} tracked outputs match SHA-256 manifest.")


if __name__ == "__main__":
    main()
