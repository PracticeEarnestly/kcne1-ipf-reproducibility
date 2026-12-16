#!/usr/bin/env python3
"""Subset FinnGen R12 IPF summary statistics to requested eQTL rsIDs."""
from __future__ import annotations

import argparse
import csv
import gzip
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--rsids", required=True, type=Path)
    parser.add_argument("--finngen", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    requested = {line.strip() for line in args.rsids.open() if line.strip()}
    fields = ["SNP", "beta.outcome", "se.outcome", "effect_allele.outcome", "other_allele.outcome", "pval.outcome", "chr.outcome", "pos.outcome"]
    matched: set[str] = set()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(args.finngen, "rt", newline="") as source, gzip.open(args.out, "wt", newline="") as output:
        reader = csv.DictReader(source, delimiter="\t")
        writer = csv.DictWriter(output, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for row in reader:
            rsids = [rsid for rsid in row["rsids"].split(";") if rsid.startswith("rs")]
            for rsid in rsids:
                if rsid not in requested or rsid in matched:
                    continue
                writer.writerow({
                    "SNP": rsid,
                    "beta.outcome": row["beta"],
                    "se.outcome": row["sebeta"],
                    "effect_allele.outcome": row["alt"],
                    "other_allele.outcome": row["ref"],
                    "pval.outcome": row["pval"],
                    "chr.outcome": row["#chrom"],
                    "pos.outcome": row["pos"],
                })
                matched.add(rsid)
    print(f"requested_rsids={len(requested)} matched_rsids={len(matched)}")


if __name__ == "__main__":
    main()
