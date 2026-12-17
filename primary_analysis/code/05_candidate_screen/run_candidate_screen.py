#!/usr/bin/env python3
"""Replay the current all-PBMC DEG/eQTLGen/FinnGen R5 screen."""
from __future__ import annotations

import argparse
import csv
import os
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "reproduced/candidate_screen/R5")
    args = parser.parse_args()
    source = Path(os.environ.get("KCNE1_PROCESSED_DIR", str(ROOT / "data/processed"))) / "candidate_screen/R5"
    args.output_dir.mkdir(parents=True, exist_ok=True)
    subprocess.run([
        sys.executable, str(Path(__file__).with_name("04_harmonise_and_screen.py")),
        "--candidates", str(source / "01_all_PBMC_DEG_candidates.tsv"),
        "--counts", str(source / "02_eqtlgen_gene_counts.tsv"),
        "--exposures", str(source / "02_eqtlgen_eligible_associations.tsv.gz"),
        "--outcomes", str(source / "03_finngen_R5_matching_outcomes.tsv.gz"),
        "--outdir", str(args.output_dir),
    ], check=True)
    with (args.output_dir / "05_all_candidate_status.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    tested = [row for row in rows if row["screen_status"] == "TESTED"]
    kcne1 = next(row for row in tested if row["gene"] == "KCNE1")
    assert len(rows) == 1695 and len(tested) == 1277
    assert sum(float(row["wald_pvalue"]) < 0.05 for row in tested) == 69
    assert int(kcne1["wald_nominal_P_rank"]) == 4
    assert abs(float(kcne1["wald_pvalue"]) - 0.0016747150305506263) < 1e-15
    print("candidate_screen_R5=PASS candidates=1695 evaluable=1277 nominal_P_lt_0.05=69 KCNE1_rank=4")


if __name__ == "__main__":
    main()
