#!/usr/bin/env python3
"""Build frozen-design GSE136831 raw-count pseudobulk libraries for the accepted lung models."""

from __future__ import annotations

import os
import gzip
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.io import mmread


def die(message: str) -> None:
    raise RuntimeError(message)


def main(run_dir: Path) -> None:
    source_dir = Path(os.environ["KCNE1_RAW_DATA_ROOT"]) / "GSE136831"
    matrix_path = source_dir / "GSE136831_RawCounts_Sparse.mtx.gz"
    genes_path = source_dir / "GSE136831_AllCells.GeneIDs.txt.gz"
    meta_path = source_dir / "GSE136831_AllCells.Samples.CellType.MetadataTable.txt.gz"
    barcode_path = source_dir / "GSE136831_AllCells.cellBarcodes.txt.gz"
    for path in (matrix_path, genes_path, meta_path, barcode_path):
        if not path.is_file():
            die(f"Missing input: {path}")

    genes = pd.read_csv(genes_path, sep="\t", compression="gzip", dtype=str)
    if genes.shape[1] < 2:
        die("Gene table must provide stable ID and symbol columns")
    genes = genes.iloc[:, :2].copy()
    genes.columns = ["gene_id", "gene_symbol"]
    if genes["gene_id"].duplicated().any():
        die("Gene IDs are not unique")
    target_rows = np.flatnonzero(genes["gene_symbol"].eq("KCNE1").to_numpy())
    if target_rows.size != 1:
        die(f"Expected one exact KCNE1 row, found {target_rows.size}")

    meta = pd.read_csv(meta_path, sep="\t", compression="gzip", dtype=str)
    barcodes = pd.read_csv(barcode_path, compression="gzip", header=None, dtype=str).iloc[:, 0].to_numpy()
    required = {"CellBarcode_Identity", "Manuscript_Identity", "Disease_Identity", "Subject_Identity"}
    if not required.issubset(meta.columns):
        die(f"Metadata missing required columns: {sorted(required - set(meta.columns))}")
    if len(meta) != len(barcodes) or not np.array_equal(meta["CellBarcode_Identity"].to_numpy(), barcodes):
        die("Metadata/barcode order mismatch")

    print("Reading sparse raw UMI matrix; this may take several minutes.", flush=True)
    with gzip.open(matrix_path, "rb") as handle:
        matrix = mmread(handle).tocsr()
    if matrix.shape != (len(genes), len(meta)):
        die(f"Matrix dimension mismatch: {matrix.shape}; expected {(len(genes), len(meta))}")
    if not np.issubdtype(matrix.dtype, np.integer):
        if not np.allclose(matrix.data, np.rint(matrix.data)):
            die("Raw count matrix is not integer valued")
        matrix.data = np.rint(matrix.data).astype(np.int64)
    if (matrix.data < 0).any():
        die("Raw count matrix contains negative entries")

    cell_types = ["cMonocyte", "ncMonocyte", "Macrophage", "Macrophage_Alveolar"]
    expected_n = {
        "cMonocyte": (26, 32),
        "ncMonocyte": (19, 25),
        "Macrophage": (28, 32),
        "Macrophage_Alveolar": (27, 32),
    }
    selected = meta.loc[
        meta["Manuscript_Identity"].isin(cell_types)
        & meta["Disease_Identity"].isin(["Control", "IPF"]),
        ["Manuscript_Identity", "Disease_Identity", "Subject_Identity"],
    ].copy()
    selected["row_index"] = selected.index.to_numpy()
    selected["n_cells"] = selected.groupby(
        ["Manuscript_Identity", "Disease_Identity", "Subject_Identity"], sort=False
    )["row_index"].transform("size")
    selected = selected.loc[selected["n_cells"] >= 10].copy()
    if selected.empty:
        die("No pseudobulk libraries remained after the minimum-cell rule")

    libraries: list[dict[str, object]] = []
    sums: list[np.ndarray] = []
    for cell_type in cell_types:
        for disease in ("Control", "IPF"):
            subset = selected.loc[
                (selected["Manuscript_Identity"] == cell_type)
                & (selected["Disease_Identity"] == disease)
            ]
            for subject, rows in subset.groupby("Subject_Identity", sort=True):
                idx = rows["row_index"].to_numpy(dtype=np.int64)
                sample = f"{subject}__{cell_type}"
                libraries.append(
                    {
                        "sample": sample,
                        "subject": subject,
                        "cell_type": cell_type,
                        "disease": disease,
                        "n_cells": int(rows["n_cells"].iloc[0]),
                    }
                )
                sums.append(np.asarray(matrix[:, idx].sum(axis=1)).ravel().astype(np.int64, copy=False))

    coldata = pd.DataFrame(libraries)
    if coldata["sample"].duplicated().any():
        die("Duplicated subject-by-subtype pseudobulk library identifier")
    observed_n = coldata.groupby(["cell_type", "disease"]).size().unstack(fill_value=0)
    for cell_type, (n_control, n_ipf) in expected_n.items():
        got = (int(observed_n.loc[cell_type, "Control"]), int(observed_n.loc[cell_type, "IPF"]))
        if got != (n_control, n_ipf):
            die(f"Frozen sample count mismatch for {cell_type}: {got}, expected {(n_control, n_ipf)}")
    if (coldata.groupby(["cell_type", "disease"])["subject"].nunique() != coldata.groupby(["cell_type", "disease"]).size()).any():
        die("Subject appears more than once within a cell type and disease group")

    counts = np.column_stack(sums)
    if counts.shape != (len(genes), len(coldata)):
        die("Pseudobulk matrix dimension mismatch")
    if (counts < 0).any() or not np.issubdtype(counts.dtype, np.integer):
        die("Pseudobulk count matrix invalid")

    obj_dir = run_dir / "objects"
    table_dir = run_dir / "tables"
    qa_dir = run_dir / "qa"
    obj_dir.mkdir(parents=True, exist_ok=True)
    table_dir.mkdir(parents=True, exist_ok=True)
    qa_dir.mkdir(parents=True, exist_ok=True)
    out_counts = obj_dir / "GSE136831_myeloid_subject_subtype_raw_counts.csv.gz"
    pd.DataFrame(counts, columns=coldata["sample"].tolist()).assign(
        gene_symbol=genes["gene_symbol"].to_numpy(), gene_id=genes["gene_id"].to_numpy()
    ).loc[:, ["gene_id", "gene_symbol", *coldata["sample"].tolist()]].to_csv(out_counts, index=False, compression="gzip")
    coldata.to_csv(table_dir / "GSE136831_myeloid_pseudobulk_coldata.tsv", sep="\t", index=False)
    qc = {
        "status": "PASS",
        "matrix_shape": [int(matrix.shape[0]), int(matrix.shape[1])],
        "n_genes": int(len(genes)),
        "n_cells": int(len(meta)),
        "kcne1_gene_id": str(genes.iloc[target_rows[0], 0]),
        "kcne1_gene_symbol": "KCNE1",
        "minimum_cells_per_library": 10,
        "retained_libraries": int(len(coldata)),
        "participants_by_subtype": {
            cell_type: {disease: int(observed_n.loc[cell_type, disease]) for disease in ("Control", "IPF")}
            for cell_type in cell_types
        },
        "copd_included": False,
    }
    with (qa_dir / "GSE136831_pseudobulk_build_qc.json").open("w") as handle:
        json.dump(qc, handle, indent=2, sort_keys=True)
    print(json.dumps(qc, indent=2, sort_keys=True), flush=True)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Usage: build_gse136831_pseudobulk.py <run_dir>")
    main(Path(sys.argv[1]).resolve())
