#!/usr/bin/env python3
"""Create review-friendly ranking, QA and provenance for the MR screen."""
from __future__ import annotations

import csv
import os
import hashlib
import json
from pathlib import Path


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--run-dir", type=Path, required=True)
    args = parser.parse_args()
    run = args.run_dir
    tables = run / "tables"
    qa = run / "qa"
    manifests = run / "manifests"
    qa.mkdir(exist_ok=True)
    manifests.mkdir(exist_ok=True)

    primary = read_tsv(tables / "03_MR_primary.tsv")
    status = read_tsv(tables / "03_gene_source_screen_status.tsv")
    primary.sort(key=lambda row: (float(row["FDR_BH"]), float(row["pval"])))
    primary_fields = list(primary[0]) if primary else []
    write_tsv(tables / "04_ranked_primary_MR.tsv", primary, primary_fields)
    kcne1 = [row for row in status if row["gene"] == "KCNE1"]
    write_tsv(tables / "04_KCNE1_screen_status.tsv", kcne1, list(status[0]))

    counts: dict[str, int] = {}
    for row in status:
        counts[row["analysis_status"]] = counts.get(row["analysis_status"], 0) + 1
    source_counts: dict[str, int] = {}
    source_bh: dict[str, int] = {}
    for row in primary:
        source_counts[row["source"]] = source_counts.get(row["source"], 0) + 1
        if float(row["FDR_BH"]) < 0.05:
            source_bh[row["source"]] = source_bh.get(row["source"], 0) + 1
    status_json = {
        "technical_status": "PASS_WITH_INTERPRETATION_LIMITS",
        "objective": "Candidate-prioritisation screen only; not causal validation or gene locking.",
        "frozen_DEG_genes": 989,
        "source_by_gene_records": len(status),
        "MR_tested_source_by_gene_records": len(primary),
        "MR_tested_by_source": source_counts,
        "BH_FDR_lt_0_05_by_source": source_bh,
        "screen_status_counts": counts,
        "KCNE1": next((row for row in primary if row["gene"] == "KCNE1" and row["source"] == "eQTLGen_phase1_whole_blood"), None),
        "MR_PRESSO": "NOT_RUN: no BH-significant primary result with >=4 harmonised instruments",
        "limitations": [
            "DICE source file is labelled MONOCYTES; it is used as a cell-enriched blood-monocyte source, not as direct proof of disease-cell regulation.",
            "eQTLGen whole-blood Z/SE is a documented standard-normal approximation.",
            "Global EUR LD pruning is conservative and not equivalent to per-gene clumping.",
            "FinnGen R12 is a Finnish IPF outcome; genetic results cannot establish causality without colocalisation and independent evidence."
        ],
    }
    (qa / "run_status.json").write_text(json.dumps(status_json, indent=2) + "\n")

    manifest_paths = [
        run / "inputs" / "DICE_MONOCYTES_significant.vcf",
        run / "inputs" / "eQTLGen_phase1_significant_cis_eQTLs.txt.gz",
        run / "inputs" / "eQTLGen_phase1_cis_README.txt",
        Path(os.environ["KCNE1_R12_OUTCOME"]),
        Path(os.environ["KCNE1_R12_DEG_FILE"]),
    ]
    source_url = {
        "DICE_MONOCYTES_significant.vcf": "https://downloads.dice-database.org/downloads/DICE_DB_1/eqtl/eqtls/MONOCYTES.vcf",
        "eQTLGen_phase1_significant_cis_eQTLs.txt.gz": "https://download.gcc.rug.nl/downloads/eqtlgen/cis-eqtl/2019-12-11-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz",
        "eQTLGen_phase1_cis_README.txt": "https://download.gcc.rug.nl/downloads/eqtlgen/cis-eqtl/README_cis",
        "finngen_R12_IPF.gz": "Local existing input; endpoint manifest verification remains recorded separately.",
        "PanelD_classical_monocyte_all_FDR_significant_DEGs.tsv": "Frozen local DESeq2-derived candidate list.",
    }
    manifest_rows = []
    for path in manifest_paths:
        manifest_rows.append({"path": str(path), "bytes": path.stat().st_size, "sha256": sha256(path), "source_url_or_note": source_url[path.name]})
    write_tsv(manifests / "input_manifest.tsv", manifest_rows, list(manifest_rows[0]))


if __name__ == "__main__":
    main()
