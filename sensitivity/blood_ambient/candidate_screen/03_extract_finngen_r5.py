#!/usr/bin/env python3
"""Subset FinnGen R5 IPF summary statistics to requested eQTL rsIDs."""
from __future__ import annotations

import argparse
import csv
import gzip
from collections import Counter
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--rsids", required=True, type=Path)
    parser.add_argument("--finngen", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--duplicates", required=True, type=Path)
    args = parser.parse_args()

    requested = {line.strip() for line in args.rsids.open() if line.strip()}
    seen = Counter()
    fields = ["SNP", "chr_outcome", "pos_outcome", "ref_outcome", "alt_outcome", "beta_outcome_alt", "se_outcome", "pval_outcome_reported", "maf_outcome"]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(args.finngen, "rt", newline="") as source, gzip.open(args.output, "wt", newline="") as output:
        reader = csv.DictReader(source, delimiter="\t")
        writer = csv.DictWriter(output, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for row in reader:
            rsids = {rsid for rsid in row["rsids"].split(";") if rsid in requested}
            for rsid in sorted(rsids):
                seen[rsid] += 1
                writer.writerow({
                    "SNP": rsid,
                    "chr_outcome": row["#chrom"],
                    "pos_outcome": row["pos"],
                    "ref_outcome": row["ref"].upper(),
                    "alt_outcome": row["alt"].upper(),
                    "beta_outcome_alt": row["beta"],
                    "se_outcome": row["sebeta"],
                    "pval_outcome_reported": row["pval"],
                    "maf_outcome": row["maf"],
                })

    with args.duplicates.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["SNP", "n_finngen_rows"], delimiter="\t")
        writer.writeheader()
        for snp, count in sorted(seen.items()):
            if count > 1:
                writer.writerow({"SNP": snp, "n_finngen_rows": count})
    print(f"requested_rsids={len(requested)} matched_unique_rsids={len(seen)} duplicate_rsids={sum(v>1 for v in seen.values())}")


if __name__ == "__main__":
    main()

