#!/usr/bin/env python3
"""Approved GSE271789 Mexico City KCNE1 pseudobulk sensitivity analysis."""
from __future__ import annotations

import gzip
import os
import hashlib
import json
import subprocess
from datetime import datetime, timezone
from pathlib import Path

import anndata as ad
import matplotlib
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp
import yaml

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

CODE_DIR = Path(__file__).resolve().parent
RUN_DIR = Path(os.environ["KCNE1_CONTEXT_RUN"]).expanduser().resolve()
if RUN_DIR == CODE_DIR or CODE_DIR in RUN_DIR.parents: raise RuntimeError("Output must be outside the code tree")
RUN_DIR.mkdir(parents=True, exist_ok=True)
SOURCE_DIR = Path(os.environ["KCNE1_GSE271789_DIR"]).expanduser().resolve()
MIN_CELLS = 10
SAMPLES = [
    ("GSM8385294", "CM1", "Control"), ("GSM8385295", "CM2", "Control"),
    ("GSM8385296", "CM3", "Control"), ("GSM8385297", "CM4", "Control"),
    ("GSM8385298", "CM5", "Control"), ("GSM8385299", "CM6", "Control"),
    ("GSM8385300", "CM7", "Control"), ("GSM8385301", "CM8", "Control"),
    ("GSM8385302", "CM9", "Control"), ("GSM8385303", "CM10", "Control"),
    ("GSM8385331", "IPFM10", "IPF"), ("GSM8385332", "IPFM3", "IPF"),
    ("GSM8385333", "IPFM7", "IPF"), ("GSM8385334", "IPFM8", "IPF"),
    ("GSM8385335", "IPFM9", "IPF"),
]
REQUIRED = ["CD14", "LYZ"]
CLASSICAL = ["FCN1", "S100A8", "S100A9"]
MONOCYTE = ["LST1", "TYROBP", "CTSS", "LILRB1"]
GATE = "CD14>0 & LYZ>0 & any(FCN1,S100A8,S100A9)>0 & any(LST1,TYROBP,CTSS,LILRB1)>0"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def paths_for(gsm: str, sample: str) -> dict[str, Path]:
    prefix = f"{gsm}_{sample}"
    return {key: SOURCE_DIR / f"{prefix}_{suffix}" for key, suffix in {
        "barcodes": "barcodes.tsv.gz", "features": "features.tsv.gz", "matrix": "matrix.mtx.gz"
    }.items()}


def features_from(path: Path) -> pd.DataFrame:
    table = pd.read_csv(path, sep="\t", header=None, compression="gzip", dtype=str)
    if table.shape[1] < 2:
        raise RuntimeError(f"STOP: invalid features table: {path}")
    return pd.DataFrame({
        "gene_id": table.iloc[:, 0], "gene_symbol": table.iloc[:, 1],
        "feature_type": table.iloc[:, 2] if table.shape[1] >= 3 else "Gene Expression",
    })


def gate(counts: sp.csr_matrix, features: pd.DataFrame) -> np.ndarray:
    symbols = features["gene_symbol"].to_numpy()
    indices = {}
    for gene in REQUIRED + CLASSICAL + MONOCYTE + ["KCNE1"]:
        hits = np.flatnonzero(symbols == gene)
        if len(hits) != 1:
            raise RuntimeError(f"STOP: expected exactly one {gene}, found {len(hits)}")
        indices[gene] = int(hits[0])
    values = counts[[indices[g] for g in REQUIRED + CLASSICAL + MONOCYTE], :].toarray()
    return ((values[0] > 0) & (values[1] > 0) &
            (values[2:5] > 0).any(axis=0) & (values[5:] > 0).any(axis=0))


def run_r(rscript: str, script: Path, arguments: list[Path], log: Path) -> None:
    command = [rscript, str(script), *map(str, arguments)]
    proc = subprocess.run(command, text=True, capture_output=True)
    log.write_text("command: " + " ".join(command) + "\n\nstdout:\n" + proc.stdout + "\n\nstderr:\n" + proc.stderr)
    if proc.returncode != 0:
        raise RuntimeError(f"STOP: R model failed; see {log}")


def main() -> None:
    task = json.loads((CODE_DIR / "analysis_config.json").read_text())
    # Historical workflow approval metadata is not part of the scientific algorithm.
    if not SOURCE_DIR.is_dir() or int(task["parameters"]["approved"]["min_cells_per_donor"]) != MIN_CELLS:
        raise RuntimeError("STOP: source directory or approved cell threshold is invalid")
    for name in ["objects", "tables", "figures", "qa", "logs", "manifests"]:
        (RUN_DIR / name).mkdir(exist_ok=True)

    reference_features = None
    count_vectors, donor_rows, source_rows = [], [], []
    for gsm, sample, group in SAMPLES:
        paths = paths_for(gsm, sample)
        if any(not path.exists() for path in paths.values()):
            raise RuntimeError(f"STOP: missing source files for {sample}")
        features = features_from(paths["features"])
        barcodes = pd.read_csv(paths["barcodes"], header=None, compression="gzip", dtype=str).iloc[:, 0]
        with gzip.open(paths["matrix"], "rb") as handle:
            counts = scipy.io.mmread(handle).tocsr()
        if counts.shape != (len(features), len(barcodes)):
            raise RuntimeError(f"STOP: dimension mismatch in {sample}: {counts.shape}")
        if reference_features is None:
            reference_features = features
        elif not reference_features.equals(features):
            raise RuntimeError(f"STOP: feature order mismatch in {sample}")
        selected = gate(counts, features)
        n_selected = int(selected.sum())
        donor_rows.append({"gsm": gsm, "donor": sample, "group": group, "cohort": "Mexico City",
                            "n_deposited_filtered_cells": int(counts.shape[1]),
                            "n_marker_gated_classical_monocytes": n_selected,
                            "min_cells_threshold": MIN_CELLS,
                            "passes_cell_threshold": n_selected >= MIN_CELLS, "marker_gate": GATE})
        if n_selected >= MIN_CELLS:
            count_vectors.append(np.asarray(counts[:, selected].sum(axis=1)).ravel().astype(np.int64))
        for kind, path in paths.items():
            source_rows.append({"gsm": gsm, "sample": sample, "group": group, "file_kind": kind,
                                "path": str(path), "bytes": path.stat().st_size, "sha256": sha256(path)})

    donors = pd.DataFrame(donor_rows)
    donors.to_csv(RUN_DIR / "tables" / "GSE271789_mexico_marker_gate_cells_per_donor.tsv", sep="\t", index=False)
    included = donors.loc[donors["passes_cell_threshold"]].copy().reset_index(drop=True)
    if len(included) != len(count_vectors):
        raise RuntimeError("STOP: pseudobulk vector/donor alignment failed")
    group_sizes = included["group"].value_counts().to_dict()
    if group_sizes.get("Control", 0) < 3 or group_sizes.get("IPF", 0) < 3:
        raise RuntimeError(f"STOP: insufficient donors after gate: {group_sizes}")
    if reference_features is None:
        raise RuntimeError("STOP: no feature table loaded")

    matrix = np.vstack(count_vectors)
    gene_keep = (matrix >= 10).sum(axis=0) >= min(group_sizes["Control"], group_sizes["IPF"])
    genes = reference_features.loc[gene_keep].reset_index(drop=True)
    matrix = matrix[:, gene_keep]
    kcne1_index = np.flatnonzero(genes["gene_symbol"].to_numpy() == "KCNE1")
    if len(kcne1_index) != 1:
        raise RuntimeError("STOP: KCNE1 is absent or non-unique after filter")
    included["library_size_marker_gated"] = matrix.sum(axis=1)
    coldata_path = RUN_DIR / "tables" / "GSE271789_mexico_classical_monocyte_pseudobulk_coldata.tsv"
    included.to_csv(coldata_path, sep="\t", index=False)
    count_table = genes.copy()
    for idx, donor in enumerate(included["donor"]):
        count_table[donor] = matrix[idx]
    counts_path = RUN_DIR / "tables" / "GSE271789_mexico_classical_monocyte_pseudobulk_counts.tsv.gz"
    count_table.to_csv(counts_path, sep="\t", index=False, compression="gzip")

    adata = ad.AnnData(X=sp.csr_matrix(matrix), obs=included.set_index("donor"), var=genes.set_index("gene_id"))
    adata.layers["counts"] = adata.X.copy()
    adata.uns["provenance"] = {"dataset": "GSE271789", "subset": "Mexico City singleton PBMC samples",
                                "unit_of_replication": "donor", "marker_gate": GATE,
                                "count_state": "Cell Ranger filtered raw integer UMI counts",
                                "overlap_note": task["metadata_decisions"]["overlap_audit"]}
    adata.write_h5ad(RUN_DIR / "objects" / "GSE271789_mexico_classical_monocyte_pseudobulk_raw_counts.h5ad")

    all_edge = RUN_DIR / "tables" / "GSE271789_mexico_edgeR_all_genes.tsv"
    gene_edge = RUN_DIR / "tables" / "GSE271789_mexico_edgeR_KCNE1.tsv"
    all_deseq = RUN_DIR / "tables" / "GSE271789_mexico_DESeq2_all_genes.tsv"
    gene_deseq = RUN_DIR / "tables" / "GSE271789_mexico_DESeq2_KCNE1.tsv"
    run_r(os.environ["KCNE1_CONTEXT_EDGER_RSCRIPT"], CODE_DIR / "run_edger_kcne1.R", [counts_path, coldata_path, all_edge, gene_edge], RUN_DIR / "logs" / "GSE271789_mexico_edgeR.log")
    run_r(os.environ["KCNE1_CONTEXT_DESEQ2_RSCRIPT"], CODE_DIR / "run_deseq2_kcne1.R", [counts_path, coldata_path, all_deseq, gene_deseq], RUN_DIR / "logs" / "GSE271789_mexico_DESeq2.log")
    edge, deseq = pd.read_csv(gene_edge, sep="\t"), pd.read_csv(gene_deseq, sep="\t")
    if len(edge) != 1 or len(deseq) != 1:
        raise RuntimeError("STOP: non-unique KCNE1 model output")

    summary = pd.DataFrame([
        {"dataset": "GSE271789_Mexico_City", "engine": "edger", "gene": "KCNE1", "log2FC_IPF_minus_Control": edge.loc[0, "log2FC_IPF_minus_Control"], "ci95_lo": np.nan, "ci95_hi": np.nan, "p_value": edge.loc[0, "p_value"], "FDR_genome_wide": edge.loc[0, "FDR_genome_wide"], "n_control": group_sizes["Control"], "n_ipf": group_sizes["IPF"], "n_genes_tested": matrix.shape[1]},
        {"dataset": "GSE271789_Mexico_City", "engine": "deseq2", "gene": "KCNE1", "log2FC_IPF_minus_Control": deseq.loc[0, "log2FC_IPF_minus_Control"], "ci95_lo": deseq.loc[0, "ci95_lo"], "ci95_hi": deseq.loc[0, "ci95_hi"], "p_value": deseq.loc[0, "p_value"], "FDR_genome_wide": deseq.loc[0, "FDR_genome_wide"], "n_control": group_sizes["Control"], "n_ipf": group_sizes["IPF"], "n_genes_tested": matrix.shape[1]},
    ])
    summary_path = RUN_DIR / "tables" / "KCNE1_GSE271789_mexico_replication_summary.tsv"
    summary.to_csv(summary_path, sep="\t", index=False)
    kcne1_counts = matrix[:, int(kcne1_index[0])]
    donor_expression = included[["gsm", "donor", "group"]].copy()
    donor_expression["KCNE1_raw_pseudobulk"] = kcne1_counts
    donor_expression["KCNE1_log2CPM"] = np.log2(1e6 * kcne1_counts / np.maximum(matrix.sum(axis=1), 1) + 1)
    donor_expression.to_csv(RUN_DIR / "tables" / "GSE271789_mexico_KCNE1_pseudobulk_by_donor.tsv", sep="\t", index=False)

    result = summary.loc[summary["engine"] == "deseq2"].iloc[0]
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 5.3))
    axes[0].axvline(0, color="black", lw=1)
    axes[0].errorbar(result["log2FC_IPF_minus_Control"], 0, xerr=[[result["log2FC_IPF_minus_Control"] - result["ci95_lo"]], [result["ci95_hi"] - result["log2FC_IPF_minus_Control"]]], fmt="o", color="#c85a5a", capsize=6, ms=10)
    axes[0].set(yticks=[0], yticklabels=["GSE271789 Mexico City"], xlabel="KCNE1 log2FC (IPF − Control)", title="Raw-count pseudobulk\n(DESeq2 implementation)")
    axes[0].text(0.02, 0.05, f"n={group_sizes['Control']} Control, {group_sizes['IPF']} IPF\nP={result['p_value']:.3g}", transform=axes[0].transAxes)
    for x, group, color in [(0, "Control", "#7f8990"), (1, "IPF", "#c85a5a")]:
        values = donor_expression.loc[donor_expression.group == group, "KCNE1_log2CPM"].to_numpy()
        axes[1].scatter(np.linspace(x - 0.11, x + 0.11, len(values)), values, color=color, s=65)
    axes[1].set(xticks=[0, 1], xticklabels=["Control", "IPF"], ylabel="KCNE1 pseudobulk log2(CPM + 1)", title="Donor-level visualisation")
    fig.suptitle("GSE271789 Mexico City PBMC classical-monocyte sensitivity analysis", y=1.02)
    fig.tight_layout()
    figure_path = RUN_DIR / "figures" / "KCNE1_GSE271789_mexico_pseudobulk.png"
    fig.savefig(figure_path, dpi=220, bbox_inches="tight")

    pd.DataFrame(source_rows).to_csv(RUN_DIR / "manifests" / "source_files_sha256.tsv", sep="\t", index=False)
    (RUN_DIR / "manifests" / "input_manifest.json").write_text(json.dumps({"created_at": datetime.now(timezone.utc).isoformat(), "dataset": "GSE271789", "subset": "Mexico City singleton PBMC samples", "samples": SAMPLES, "source_files": source_rows}, indent=2))
    qa = {"checked_at": datetime.now(timezone.utc).isoformat(), "technical_status": "pass", "target_gene": "KCNE1", "source_dataset": "GSE271789", "subset": "Mexico City singleton PBMC samples only", "min_cells_per_donor": MIN_CELLS, "donors_after_gate": group_sizes, "n_genes_tested": int(matrix.shape[1]), "marker_gate": GATE, "source_files": source_rows, "checks": {"all_expected_files_present": True, "matrix_feature_barcode_dimensions_match": True, "feature_order_matches_all_samples": True, "all_donors_pass_minimum_target_cells": bool(included.passes_cell_threshold.all()), "kcne1_present_once_after_filter": True, "edgeR_and_DESeq2_completed": True}, "scientific_acceptance": "pending_human_review", "unresolved_scientific_review": ["Marker-based classical-monocyte identity is provisional because per-cell author labels were not used.", "Mexico City recruitment establishes geographic separation from the Yale/New Haven discovery cohort, but direct person-level cross-accession donor linkage is unavailable.", "This is a geographic-independence sensitivity cohort, not deterministic complete donor de-duplication."], "outputs": {"summary": str(summary_path), "figure": str(figure_path)}}
    (RUN_DIR / "qa" / "qa_report.json").write_text(json.dumps(qa, indent=2))
    print(summary.to_string(index=False))
    print(f"QA: {RUN_DIR / 'qa' / 'qa_report.json'}")


if __name__ == "__main__":
    main()
