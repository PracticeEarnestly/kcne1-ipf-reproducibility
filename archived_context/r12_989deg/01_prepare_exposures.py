#!/usr/bin/env python3
"""Extract the frozen DEG-panel cis-eQTL instruments from public sources.

The script intentionally preserves the source-specific association scale.  For
eQTLGen, which releases Z statistics rather than beta/SE, beta=Z/sqrt(N) and
SE=1/sqrt(N) are a standard-normal approximation, explicitly labelled in the
output.  For DICE, SE is reconstructed from the released beta and two-sided P.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import math
from pathlib import Path
from statistics import NormalDist


P_THRESHOLD = 5e-8
NORMAL = NormalDist()


def parse_info(value: str) -> dict[str, str]:
    return dict(item.split("=", 1) for item in value.split(";") if "=" in item)


def p_to_abs_z(pvalue: float) -> float:
    if not 0 <= pvalue < 1:
        return math.nan
    # `1 - p/2` rounds to one for very small P values.  The tail expression
    # remains numerically stable and is adequate for reconstructing a reported
    # beta/SE ratio.  A printed zero is treated as the smallest positive float,
    # hence its reconstructed SE is conservative and is labelled downstream.
    bounded_p = max(pvalue, float.fromhex("0x0.0000000000001p-1022"))
    return math.sqrt(-2 * math.log(bounded_p / 2))


def write_row(handle, row: dict[str, object]) -> None:
    handle.writerow({key: "" if value is None else value for key, value in row.items()})


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--deg", required=True, type=Path)
    parser.add_argument("--dice", required=True, type=Path)
    parser.add_argument("--eqtlgen", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    args = parser.parse_args()

    args.outdir.mkdir(parents=True, exist_ok=True)
    with args.deg.open(newline="") as handle:
        deg_rows = list(csv.DictReader(handle, delimiter="\t"))
    genes = {row["gene"].upper() for row in deg_rows}
    if len(deg_rows) != 989 or len(genes) != 989:
        raise ValueError("Frozen DEG input must contain exactly 989 unique genes")

    fields = [
        "source", "source_gene", "SNP", "chr", "pos", "beta.exposure",
        "se.exposure", "effect_allele.exposure", "other_allele.exposure",
        "pval.exposure", "samplesize.exposure", "effect_scale_note",
    ]
    exposure_file = args.outdir / "01_exposure_preclump.tsv.gz"
    summary = {gene: {"DICE_monocytes": 0, "eQTLGen_whole_blood": 0} for gene in genes}
    requested_snps: set[str] = set()

    with gzip.open(exposure_file, "wt", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=fields, delimiter="\t")
        writer.writeheader()

        with args.dice.open() as handle:
            for line in handle:
                if line.startswith("#"):
                    continue
                chrom, pos, snp, ref, alt, _, _, info = line.rstrip("\n").split("\t")
                if not snp.startswith("rs"):
                    continue
                meta = parse_info(info)
                gene = meta.get("GeneSymbol", "").upper()
                pvalue = float(meta.get("Pvalue", "nan"))
                beta = float(meta.get("Beta", "nan"))
                if gene not in genes or not math.isfinite(pvalue) or pvalue > P_THRESHOLD or beta == 0:
                    continue
                abs_z = p_to_abs_z(pvalue)
                if not math.isfinite(abs_z) or abs_z == 0:
                    continue
                write_row(writer, {
                    "source": "DICE_blood_monocytes",
                    "source_gene": gene,
                    "SNP": snp,
                    "chr": chrom.removeprefix("chr"),
                    "pos": pos,
                    "beta.exposure": beta,
                    "se.exposure": abs(beta) / abs_z,
                    "effect_allele.exposure": alt,
                    "other_allele.exposure": ref,
                    "pval.exposure": pvalue,
                    "samplesize.exposure": None,
                    "effect_scale_note": "Released DICE beta; SE reconstructed from released two-sided P (tail approximation; printed P=0 uses minimum-positive-float bound)",
                })
                summary[gene]["DICE_monocytes"] += 1
                requested_snps.add(snp)

        with gzip.open(args.eqtlgen, "rt", newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                gene = row["GeneSymbol"].upper()
                pvalue = float(row["Pvalue"])
                if gene not in genes or pvalue > P_THRESHOLD:
                    continue
                samples = float(row["NrSamples"])
                if samples <= 0:
                    continue
                se = 1 / math.sqrt(samples)
                write_row(writer, {
                    "source": "eQTLGen_phase1_whole_blood",
                    "source_gene": gene,
                    "SNP": row["SNP"],
                    "chr": row["SNPChr"],
                    "pos": row["SNPPos"],
                    "beta.exposure": float(row["Zscore"]) * se,
                    "se.exposure": se,
                    "effect_allele.exposure": row["AssessedAllele"],
                    "other_allele.exposure": row["OtherAllele"],
                    "pval.exposure": pvalue,
                    "samplesize.exposure": int(samples),
                    "effect_scale_note": "Z/sqrt(N) standard-normal approximation from released eQTLGen Z-score and NrSamples",
                })
                summary[gene]["eQTLGen_whole_blood"] += 1
                requested_snps.add(row["SNP"])

    with (args.outdir / "01_gene_preclump_counts.tsv").open("w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=["gene", "DICE_monocytes", "eQTLGen_whole_blood"], delimiter="\t")
        writer.writeheader()
        for gene in sorted(genes):
            writer.writerow({"gene": gene, **summary[gene]})
    with (args.outdir / "01_requested_rsids.txt").open("w") as output:
        output.write("\n".join(sorted(requested_snps)) + "\n")
    print(f"genes={len(genes)} requested_rsids={len(requested_snps)} exposure_file={exposure_file}")


if __name__ == "__main__":
    main()
