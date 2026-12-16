#!/usr/bin/env python3
"""Build exact-barcode, donor-level GSE135893 pseudobulk libraries.

The public metadata is a verified subset of the raw matrix columns. It is
therefore mapped by barcode, never by raw column position or assumed order.
"""

from __future__ import annotations

import argparse
import os
import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.io import mmread


ROOT = Path(os.environ["KCNE1_GSE135893_DIR"]).expanduser().resolve()
CELL_TYPES = ["Monocytes", "Macrophages", "Proliferating Macrophages"]
DISEASES = ["Control", "IPF"]
MIN_CELLS = 10


def die(message: str) -> None:
    raise RuntimeError(message)


def main(run_dir: Path) -> None:
    files = {
        "matrix": ROOT / "GSE135893_matrix.mtx.gz",
        "genes": ROOT / "GSE135893_genes.tsv.gz",
        "barcodes": ROOT / "GSE135893_barcodes.tsv.gz",
        "metadata": ROOT / "GSE135893_IPF_metadata.csv.gz",
    }
    if not all(path.is_file() for path in files.values()):
        die("Missing one or more GSE135893 public input files")
    for folder in ("objects", "tables", "qa", "logs", "environment"):
        (run_dir / folder).mkdir(parents=True, exist_ok=True)

    genes = [line.rstrip("\n") for line in gzip.open(files["genes"], "rt")]
    kcne1_rows = [index for index, symbol in enumerate(genes) if symbol == "KCNE1"]
    if len(kcne1_rows) != 1:
        die(f"Expected one KCNE1 row, found {len(kcne1_rows)}")
    barcodes = [line.rstrip("\n") for line in gzip.open(files["barcodes"], "rt")]
    if len(barcodes) != len(set(barcodes)):
        die("Raw matrix barcodes are not unique")
    barcode_to_column = {barcode: index for index, barcode in enumerate(barcodes)}
    metadata = pd.read_csv(files["metadata"], index_col=0)
    required = {"Diagnosis", "orig.ident", "celltype"}
    if not required.issubset(metadata.columns):
        die(f"Metadata missing fields: {sorted(required - set(metadata.columns))}")
    missing_metadata_barcodes = metadata.index.difference(barcode_to_column)
    if len(missing_metadata_barcodes) != 0:
        die(f"Metadata contains {len(missing_metadata_barcodes)} barcodes absent from raw matrix")
    metadata = metadata.copy()
    metadata["column_index"] = metadata.index.map(barcode_to_column).astype(np.int64)
    selected = metadata.loc[
        metadata["Diagnosis"].isin(DISEASES) & metadata["celltype"].isin(CELL_TYPES),
        ["Diagnosis", "orig.ident", "celltype", "column_index"],
    ].copy()
    if selected.empty:
        die("No author-labelled GSE135893 cells in the approved groups")

    group_sizes = (
        selected.groupby(["celltype", "Diagnosis", "orig.ident"], as_index=False)
        .size()
        .rename(columns={"size": "n_cells"})
    )
    retained = group_sizes.loc[group_sizes["n_cells"] >= MIN_CELLS].copy()
    retained_keys = set(zip(retained["celltype"], retained["Diagnosis"], retained["orig.ident"]))
    selected = selected.loc[
        selected.apply(lambda row: (row["celltype"], row["Diagnosis"], row["orig.ident"]) in retained_keys, axis=1)
    ].copy()
    observed = retained.groupby(["celltype", "Diagnosis"]).size().unstack(fill_value=0)
    for cell_type in CELL_TYPES:
        for disease in DISEASES:
            if int(observed.loc[cell_type, disease]) < 2:
                die(f"Fewer than two retained donors for {cell_type} {disease}")

    print("Reading GSE135893 sparse raw UMI matrix.", flush=True)
    with gzip.open(files["matrix"], "rb") as handle:
        matrix = mmread(handle).tocsr()
    if matrix.shape != (len(genes), len(barcodes)):
        die(f"Matrix dimensions {matrix.shape} do not match annotation files")
    if not np.issubdtype(matrix.dtype, np.integer):
        if not np.allclose(matrix.data, np.rint(matrix.data)):
            die("Raw matrix is not integer-valued")
        matrix.data = np.rint(matrix.data).astype(np.int64)
    if (matrix.data < 0).any():
        die("Raw matrix contains negative counts")

    libraries: list[dict[str, object]] = []
    sums: list[np.ndarray] = []
    for cell_type in CELL_TYPES:
        for disease in DISEASES:
            group = selected.loc[(selected["celltype"] == cell_type) & (selected["Diagnosis"] == disease)]
            for donor, donor_cells in group.groupby("orig.ident", sort=True):
                indices = donor_cells["column_index"].to_numpy(dtype=np.int64)
                sample = f"{donor}__{cell_type.replace(' ', '_')}"
                libraries.append(
                    {
                        "sample": sample,
                        "subject": donor,
                        "cell_type": cell_type,
                        "disease": disease,
                        "n_cells": int(len(indices)),
                    }
                )
                sums.append(np.asarray(matrix[:, indices].sum(axis=1)).ravel().astype(np.int64, copy=False))
    coldata = pd.DataFrame(libraries)
    if coldata["sample"].duplicated().any() or not coldata["subject"].notna().all():
        die("Invalid pseudobulk library identifiers")
    counts = np.column_stack(sums)
    if counts.shape != (len(genes), len(coldata)) or (counts < 0).any():
        die("Invalid pseudobulk count matrix")
    detected_fraction = (counts > 0).mean(axis=1)
    out_counts = pd.DataFrame(counts, columns=coldata["sample"].tolist())
    out_counts.insert(0, "gene_symbol", genes)
    out_counts.insert(0, "feature_index", np.arange(1, len(genes) + 1, dtype=int))
    out_counts.to_csv(
        run_dir / "objects" / "GSE135893_author_label_subject_pseudobulk_raw_counts.csv.gz",
        index=False,
        compression="gzip",
    )
    coldata.to_csv(run_dir / "tables" / "GSE135893_author_label_pseudobulk_coldata.tsv", sep="\t", index=False)
    pd.DataFrame(
        {
            "feature_index": np.arange(1, len(genes) + 1, dtype=int),
            "gene_symbol": genes,
            "detected_fraction_across_retained_libraries": detected_fraction,
        }
    ).to_csv(run_dir / "tables" / "GSE135893_author_label_feature_detection.tsv", sep="\t", index=False)
    qc = {
        "status": "PASS",
        "matrix_shape": [int(matrix.shape[0]), int(matrix.shape[1])],
        "n_metadata_rows": int(len(metadata)),
        "n_metadata_barcodes_missing_from_matrix": int(len(missing_metadata_barcodes)),
        "metadata_is_barcode_defined_subset": True,
        "kcne1_feature_index": int(kcne1_rows[0] + 1),
        "minimum_cells_per_library": MIN_CELLS,
        "retained_libraries": int(len(coldata)),
        "participants_by_author_label": {
            cell_type: {disease: int(observed.loc[cell_type, disease]) for disease in DISEASES}
            for cell_type in CELL_TYPES
        },
        "labels_are_author_provided": True,
        "fine_myeloid_subtype_labels_available": False,
    }
    with (run_dir / "qa" / "GSE135893_pseudobulk_build_qc.json").open("w", encoding="utf-8") as handle:
        json.dump(qc, handle, indent=2, sort_keys=True)
    print(json.dumps(qc, indent=2, sort_keys=True), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("run_dir", type=Path)
    args = parser.parse_args()
    main(args.run_dir.resolve())
