#!/usr/bin/env python3
"""Extract eligible eQTLGen cis-eQTLs for all disease-DEG candidates."""
from __future__ import annotations

import argparse
import csv
import gzip
import math
from collections import Counter
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--candidates", required=True, type=Path)
    parser.add_argument("--eqtlgen", required=True, type=Path)
    parser.add_argument("--out-associations", required=True, type=Path)
    parser.add_argument("--out-counts", required=True, type=Path)
    parser.add_argument("--out-rsids", required=True, type=Path)
    parser.add_argument("--p-threshold", type=float, default=5e-8)
    parser.add_argument("--min-f", type=float, default=10.0)
    args = parser.parse_args()

    with args.candidates.open(newline="") as handle:
        candidates = list(csv.DictReader(handle, delimiter="\t"))
    genes = {r["gene"] for r in candidates}
    counts = Counter()
    requested: set[str] = set()
    fields = [
        "gene", "ensembl_gene", "SNP", "chr", "pos", "assessed_allele", "other_allele",
        "zscore", "n_samples", "pval_exposure", "F_statistic", "beta_exposure_approx",
        "se_exposure_approx", "effect_scale_note",
    ]

    args.out_associations.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(args.eqtlgen, "rt", newline="") as source, gzip.open(args.out_associations, "wt", newline="") as output:
        reader = csv.DictReader(source, delimiter="\t")
        writer = csv.DictWriter(output, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for row in reader:
            gene = row["GeneSymbol"].upper()
            if gene not in genes:
                continue
            try:
                pvalue = float(row["Pvalue"])
                zscore = float(row["Zscore"])
                samples = int(float(row["NrSamples"]))
            except (TypeError, ValueError):
                continue
            f_stat = zscore * zscore
            if not (math.isfinite(pvalue) and math.isfinite(zscore) and samples > 0):
                continue
            if pvalue >= args.p_threshold or f_stat < args.min_f:
                continue
            snp = row["SNP"]
            se = 1.0 / math.sqrt(samples)
            writer.writerow({
                "gene": gene,
                "ensembl_gene": row["Gene"],
                "SNP": snp,
                "chr": row["SNPChr"],
                "pos": row["SNPPos"],
                "assessed_allele": row["AssessedAllele"].upper(),
                "other_allele": row["OtherAllele"].upper(),
                "zscore": zscore,
                "n_samples": samples,
                "pval_exposure": pvalue,
                "F_statistic": f_stat,
                "beta_exposure_approx": zscore * se,
                "se_exposure_approx": se,
                "effect_scale_note": "eQTLGen released Z divided by sqrt(N); approximate standardized-expression scale",
            })
            counts[gene] += 1
            if snp.startswith("rs"):
                requested.add(snp)

    with args.out_counts.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["gene", "n_eligible_eqtlgen_cis_eqtls"], delimiter="\t")
        writer.writeheader()
        for gene in sorted(genes):
            writer.writerow({"gene": gene, "n_eligible_eqtlgen_cis_eqtls": counts[gene]})
    with args.out_rsids.open("w") as handle:
        handle.write("\n".join(sorted(requested)) + "\n")
    print(f"candidate_genes={len(genes)} genes_with_eligible_eqtl={sum(v>0 for v in counts.values())} eligible_associations={sum(counts.values())} requested_rsids={len(requested)}")


if __name__ == "__main__":
    main()

