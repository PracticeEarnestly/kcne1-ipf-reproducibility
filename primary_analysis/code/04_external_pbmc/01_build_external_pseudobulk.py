#!/usr/bin/env python3
"""Build donor-level raw-count pseudobulks for external KCNE1 replication.

This script deliberately keeps source GEO files read-only.  It does not use
KCNE1 to define any cells.  GSE264196 uses the deposited author label; because
GSE249513 lacks a deposited cell-type label, its CD14-positive classical
monocytes are a provisional, predeclared marker gate defined below.
"""

from __future__ import annotations

import gc
import gzip
import hashlib
import importlib.metadata as ilm
import json
import os
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import io, sparse


RUN_DIR = Path(os.environ['KCNE1_EXTERNAL_OUTPUT_ROOT']).expanduser().resolve()
SOURCE_ROOT = Path(os.environ["KCNE1_RAW_DATA_ROOT"])
GSE249513_DIR = SOURCE_ROOT / "GSE249513"
GSE264196_DIR = SOURCE_ROOT / "GSE264196"
TABLE_DIR = RUN_DIR / "tables"
OBJECT_DIR = RUN_DIR / "objects"
FIGURE_DIR = RUN_DIR / "figures"
QA_DIR = RUN_DIR / "qa"
MANIFEST_DIR = RUN_DIR / "manifests"
LOG_DIR = RUN_DIR / "logs"
CODE_DIR = RUN_DIR / "code"

MIN_CELLS_PER_DONOR = 10
TARGET_GENE = "KCNE1"
GSE249513_CLASSICAL_GATE = {
    "required": ["CD14", "LYZ"],
    "classical_any": ["FCN1", "S100A8", "S100A9"],
    "monocyte_any": ["LST1", "TYROBP", "CTSS", "LILRB1"],
}
GSE264196_PRIMARY_LABEL = "CD14+CD163-HLA-DRhi Mono"


def ensure_directories() -> None:
    for directory in (TABLE_DIR, OBJECT_DIR, FIGURE_DIR, QA_DIR, MANIFEST_DIR, LOG_DIR):
        directory.mkdir(parents=True, exist_ok=True)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def make_unique(values: pd.Index) -> pd.Index:
    """Make repeated gene symbols unique without changing the first instance."""
    seen: dict[str, int] = {}
    out: list[str] = []
    for value in values.astype(str):
        if value not in seen:
            seen[value] = 0
            out.append(value)
        else:
            seen[value] += 1
            out.append(f"{value}-{seen[value]}")
    return pd.Index(out, dtype="object")


def require_genes(genes: pd.Index, requested: list[str]) -> dict[str, int]:
    lookup = {gene: index for index, gene in enumerate(genes)}
    missing = [gene for gene in requested if gene not in lookup]
    if missing:
        raise RuntimeError(f"STOP: expected marker genes are absent: {missing}")
    return lookup


def nonzero_vector(matrix: sparse.csr_matrix, index: int) -> np.ndarray:
    return np.asarray(matrix[:, index].todense()).ravel() > 0


def write_tsv(frame: pd.DataFrame, path: Path, *, index: bool = False) -> None:
    compression = "gzip" if path.suffix == ".gz" else None
    frame.to_csv(path, sep="\t", index=index, compression=compression)


def parse_deposited_count_line(line: bytes, n_cells: int) -> tuple[str, np.ndarray]:
    """Parse one semicolon-delimited genes-by-cells row without a dense matrix."""
    gene_bytes, values_bytes = line.rstrip(b"\r\n").split(b";", maxsplit=1)
    gene = gene_bytes.strip().strip(b'"').decode("utf-8")
    values = np.fromstring(values_bytes, dtype=np.int64, sep=";")
    if values.size != n_cells:
        raise RuntimeError(f"STOP: malformed deposited count row for {gene}: {values.size} != {n_cells}")
    return gene, values


def build_gse249513_streaming_pseudobulk() -> tuple[Path, Path, Path, dict]:
    """Stream the very wide deposited count table twice and never densify it.

    Pass 1 reads only the predeclared marker rows.  Pass 2 aggregates every
    gene directly into seven donor-level raw-count pseudobulk libraries.
    """
    annotation_path = GSE249513_DIR / "GSE249513_annotations.txt.gz"
    matrix_path = GSE249513_DIR / "GSE249513_Data.csv.gz"
    sample_map = pd.read_csv(annotation_path, compression="gzip", dtype=str)
    if set(sample_map.columns) != {"Sample_Name", "ID"}:
        raise RuntimeError(f"STOP: unexpected GSE249513 annotation columns: {sample_map.columns.tolist()}")
    sample_map["disease_group"] = np.where(
        sample_map["Sample_Name"].str.startswith("ipf", na=False), "IPF",
        np.where(sample_map["Sample_Name"].str.startswith("cntrl", na=False), "Control", "Excluded"),
    )
    approved_samples = sample_map.loc[sample_map["disease_group"].isin(["IPF", "Control"])].copy()
    if approved_samples.groupby("disease_group")["Sample_Name"].nunique().to_dict() != {"Control": 3, "IPF": 4}:
        raise RuntimeError("STOP: GSE249513 does not contain the expected 3 Control and 4 IPF donors")
    all_id_to_sample = sample_map.set_index("ID")["Sample_Name"].to_dict()
    sample_to_group = approved_samples.set_index("Sample_Name")["disease_group"].to_dict()
    donor_order = approved_samples.sort_values(["disease_group", "Sample_Name"])["Sample_Name"].tolist()
    donor_to_code = {donor: index for index, donor in enumerate(donor_order)}

    with gzip.open(matrix_path, "rb") as handle:
        header = handle.readline().decode("utf-8").rstrip("\r\n").split(";")
    barcodes = pd.Index([item.strip('"') for item in header[1:] if item != ""])
    n_cells = len(barcodes)
    print(f"GSE249513 stream setup: {n_cells} cells", flush=True)
    sample_ids = barcodes.to_series(index=barcodes).str.rsplit("-", n=1).str[-1]
    unknown_ids = sorted(set(sample_ids) - set(all_id_to_sample))
    if unknown_ids:
        raise RuntimeError(f"STOP: GSE249513 cell barcodes contain unmapped sample IDs: {unknown_ids[:10]}")
    cell_donors = sample_ids.map(all_id_to_sample).to_numpy()
    retained_cohort = np.isin(cell_donors, donor_order)
    donor_codes = np.full(n_cells, -1, dtype=np.int16)
    donor_codes[retained_cohort] = np.array([donor_to_code[donor] for donor in cell_donors[retained_cohort]], dtype=np.int16)
    marker_genes = sorted(set(sum(GSE249513_CLASSICAL_GATE.values(), [])))
    marker_detected: dict[str, np.ndarray] = {}
    with gzip.open(matrix_path, "rb") as handle:
        next(handle)
        for line in handle:
            gene, values = parse_deposited_count_line(line, n_cells)
            if gene in marker_genes:
                marker_detected[gene] = values > 0
                if len(marker_detected) == len(marker_genes):
                    break
    missing_markers = sorted(set(marker_genes) - set(marker_detected))
    if missing_markers:
        raise RuntimeError(f"STOP: expected GSE249513 marker rows are absent: {missing_markers}")
    required = np.logical_and.reduce([marker_detected[gene] for gene in GSE249513_CLASSICAL_GATE["required"]])
    classical_any = np.logical_or.reduce([marker_detected[gene] for gene in GSE249513_CLASSICAL_GATE["classical_any"]])
    monocyte_any = np.logical_or.reduce([marker_detected[gene] for gene in GSE249513_CLASSICAL_GATE["monocyte_any"]])
    keep = retained_cohort & required & classical_any & monocyte_any
    if not keep.any():
        raise RuntimeError("STOP: GSE249513 provisional classical-monocyte marker gate selected no cells")
    print(f"GSE249513 marker gate: {int(keep.sum())} cells", flush=True)
    selected_codes = donor_codes[keep]
    cell_counts = np.bincount(selected_codes, minlength=len(donor_order)).astype(int)
    donor_meta = pd.DataFrame(
        {
            "donor_id": donor_order,
            "disease_group": [sample_to_group[donor] for donor in donor_order],
            "n_cells": cell_counts,
            "included": cell_counts >= MIN_CELLS_PER_DONOR,
        }
    )
    observed = donor_meta.loc[donor_meta["included"]].groupby("disease_group")["donor_id"].nunique().to_dict()
    expected = {"Control": 3, "IPF": 4}
    if observed != expected:
        raise RuntimeError(f"STOP: GSE249513 insufficient eligible donors after min-cell gate: {observed}; expected {expected}")
    write_tsv(donor_meta, TABLE_DIR / "GSE249513_marker_gate_cells_per_donor.tsv")

    genes_out: list[str] = []
    rows_out: list[np.ndarray] = []
    seen: dict[str, int] = {}
    with gzip.open(matrix_path, "rb") as handle:
        next(handle)
        for row_number, line in enumerate(handle, start=1):
            gene, values = parse_deposited_count_line(line, n_cells)
            if gene in seen:
                seen[gene] += 1
                gene = f"{gene}-{seen[gene]}"
            else:
                seen[gene] = 0
            aggregate = np.bincount(selected_codes, weights=values[keep], minlength=len(donor_order)).astype(np.int64)
            genes_out.append(gene)
            rows_out.append(aggregate)
            if row_number % 5000 == 0:
                print(f"GSE249513 aggregate pass: {row_number} genes", flush=True)
    genes = pd.Index(genes_out, dtype="object")
    counts = np.vstack(rows_out)
    included = donor_meta.loc[donor_meta["included"]].copy().reset_index(drop=True)
    included_codes = [donor_to_code[donor] for donor in included["donor_id"]]
    counts = counts[:, included_codes]
    if TARGET_GENE not in genes:
        raise RuntimeError(f"STOP: {TARGET_GENE} absent from GSE249513 pseudobulk count matrix")
    counts_path = TABLE_DIR / "GSE249513_classical_monocyte_pseudobulk_counts.tsv.gz"
    coldata_path = TABLE_DIR / "GSE249513_classical_monocyte_pseudobulk_coldata.tsv"
    per_donor_path = TABLE_DIR / "GSE249513_KCNE1_pseudobulk_by_donor.tsv"
    frame = pd.DataFrame(counts, index=genes, columns=included["donor_id"].astype(str))
    frame.index.name = "gene"
    write_tsv(frame, counts_path, index=True)
    write_tsv(included, coldata_path)
    kcne1 = frame.loc[TARGET_GENE].to_numpy(dtype=np.int64)
    library_sizes = counts.sum(axis=0)
    per_donor = included.loc[:, ["donor_id", "disease_group", "n_cells"]].copy()
    per_donor["KCNE1_raw_count"] = kcne1
    per_donor["library_size"] = library_sizes
    per_donor["KCNE1_CPM"] = kcne1 / library_sizes * 1_000_000
    per_donor["KCNE1_log2CPM_plus1"] = np.log2(per_donor["KCNE1_CPM"] + 1.0)
    write_tsv(per_donor, per_donor_path)
    donor_object = ad.AnnData(
        X=sparse.csr_matrix(counts.T),
        obs=included.set_index("donor_id"),
        var=pd.DataFrame(index=genes),
    )
    donor_object.layers["counts"] = donor_object.X.copy()
    donor_object.uns["source_dataset"] = "GSE249513"
    donor_object.uns["unit"] = "donor_level_raw_count_pseudobulk"
    donor_object.uns["target_cell_definition"] = "provisional_CD14_LYZ_classical_monocyte_marker_gate"
    object_path = OBJECT_DIR / "GSE249513_classical_monocyte_pseudobulk_raw_counts.h5ad"
    donor_object.write_h5ad(object_path, compression="gzip")
    audit = {
        "dataset": "GSE249513",
        "source_matrix_shape_genes_by_cells": [int(len(genes)), int(n_cells)],
        "n_cells_marker_gated": int(keep.sum()),
        "n_cells_excluded_non_IPF_control": int((~retained_cohort).sum()),
        "n_donors_marker_gated": int(len(donor_order)),
        "marker_gate": GSE249513_CLASSICAL_GATE,
        "author_cell_type_annotation_available": False,
        "cell_type_status": "provisional_marker_gate_pending_scientific_review",
        "per_donor_cell_counts": donor_meta.to_dict(orient="records"),
        "n_eligible_donors": int(len(included)),
        "eligible_donors_by_group": observed,
        "min_cells_per_donor": MIN_CELLS_PER_DONOR,
        "n_tested_genes_before_filter": int(len(genes)),
        "kcne1_nonzero_donors": int((kcne1 > 0).sum()),
        "object": str(object_path),
    }
    return counts_path, coldata_path, per_donor_path, audit


def build_gse264196() -> tuple[sparse.csr_matrix, pd.Index, pd.DataFrame, dict]:
    metadata_path = GSE264196_DIR / "GSE264196_metadata.csv.gz"
    matrix_path = GSE264196_DIR / "GSE264196_matrix.mtx.gz"
    genes_path = GSE264196_DIR / "GSE264196_genes.tsv.gz"
    barcodes_path = GSE264196_DIR / "GSE264196_barcodes.tsv.gz"
    print("GSE264196 loading deposited sparse matrix and author metadata", flush=True)
    metadata = pd.read_csv(metadata_path, compression="gzip", index_col=0)
    genes_frame = pd.read_csv(genes_path, compression="gzip", sep="\t", header=None, dtype=str)
    barcodes = pd.read_csv(barcodes_path, compression="gzip", sep="\t", header=None, dtype=str).iloc[:, 0].astype(str)
    if genes_frame.shape[1] < 1:
        raise RuntimeError("STOP: GSE264196 gene table is empty")
    genes = make_unique(pd.Index(genes_frame.iloc[:, 0].astype(str)))
    with gzip.open(matrix_path, "rb") as handle:
        matrix = io.mmread(handle).transpose().tocsr().astype(np.int32)
    if matrix.shape != (len(barcodes), len(genes)):
        raise RuntimeError(
            f"STOP: GSE264196 dimensions mismatch: matrix={matrix.shape}, barcodes={len(barcodes)}, genes={len(genes)}"
        )
    metadata.index = metadata.index.astype(str)
    metadata = metadata.reindex(barcodes.to_numpy())
    required_columns = {"orig.ident", "Disease_Group", "CellType"}
    missing_columns = sorted(required_columns - set(metadata.columns))
    if missing_columns or metadata[list(required_columns)].isna().any().any():
        raise RuntimeError(f"STOP: GSE264196 metadata is incomplete: missing={missing_columns}")
    group = metadata["Disease_Group"].astype(str)
    selected = group.isin(["IPF", "CTRL"]) & (metadata["CellType"].astype(str) == GSE264196_PRIMARY_LABEL)
    if selected.sum() == 0:
        raise RuntimeError("STOP: GSE264196 deposited classical-monocyte author label selected no cells")
    selected_mask = selected.to_numpy()
    selected_barcodes = barcodes.loc[selected_mask].to_numpy()
    obs = pd.DataFrame(
        {
            "barcode": selected_barcodes,
            "donor_id": metadata.loc[selected, "orig.ident"].astype(str).to_numpy(),
            "disease_group": group.loc[selected].replace({"CTRL": "Control"}).to_numpy(),
            "author_cell_type": metadata.loc[selected, "CellType"].astype(str).to_numpy(),
            "target_cell_definition": "author_label_CD14_CD163_negative_HLA_DR_high_monocyte",
        },
        index=selected_barcodes,
    )
    target = matrix[selected_mask].tocsr()
    if matrix.data.size and (matrix.data.min() < 0 or not np.issubdtype(matrix.data.dtype, np.integer)):
        raise RuntimeError("STOP: GSE264196 matrix is not non-negative integer count data")
    per_donor = (
        obs.assign(n_cells=1)
        .groupby(["donor_id", "disease_group"], as_index=False)["n_cells"]
        .sum()
        .sort_values(["disease_group", "donor_id"])
    )
    expected = {"Control": 4, "IPF": 6}
    observed = per_donor.groupby("disease_group")["donor_id"].nunique().to_dict()
    if observed != expected:
        raise RuntimeError(f"STOP: GSE264196 donor groups differ from expected {expected}: observed={observed}")
    audit = {
        "dataset": "GSE264196",
        "source_matrix_shape_genes_by_cells": [int(matrix.shape[1]), int(matrix.shape[0])],
        "n_cells_author_labeled": int(selected.sum()),
        "n_donors_author_labeled": int(obs["donor_id"].nunique()),
        "author_cell_type_annotation_available": True,
        "primary_author_label": GSE264196_PRIMARY_LABEL,
        "per_donor_cell_counts": per_donor.to_dict(orient="records"),
    }
    write_tsv(per_donor, TABLE_DIR / "GSE264196_author_label_cells_per_donor.tsv")
    return target, genes, obs, audit


def construct_pseudobulk(
    dataset: str,
    matrix: sparse.csr_matrix,
    genes: pd.Index,
    obs: pd.DataFrame,
) -> tuple[Path, Path, Path, dict]:
    donor_meta = []
    vectors = []
    for donor in sorted(obs["donor_id"].astype(str).unique()):
        positions = np.flatnonzero(obs["donor_id"].astype(str).to_numpy() == donor)
        group_values = obs.iloc[positions]["disease_group"].unique().tolist()
        if len(group_values) != 1:
            raise RuntimeError(f"STOP: {dataset} donor {donor} has ambiguous disease group {group_values}")
        if len(positions) < MIN_CELLS_PER_DONOR:
            donor_meta.append({"donor_id": donor, "disease_group": group_values[0], "n_cells": len(positions), "included": False})
            continue
        vectors.append(np.asarray(matrix[positions].sum(axis=0)).ravel().astype(np.int64))
        donor_meta.append({"donor_id": donor, "disease_group": group_values[0], "n_cells": len(positions), "included": True})
    coldata = pd.DataFrame(donor_meta)
    included = coldata.loc[coldata["included"]].copy().reset_index(drop=True)
    expected = {"Control": 3, "IPF": 4} if dataset == "GSE249513" else {"Control": 4, "IPF": 6}
    observed = included.groupby("disease_group")["donor_id"].nunique().to_dict()
    if observed != expected:
        raise RuntimeError(f"STOP: {dataset} insufficient eligible donors after min-cell gate: {observed}; expected {expected}")
    counts = np.column_stack(vectors)
    if counts.shape != (len(genes), len(included)):
        raise RuntimeError("STOP: pseudobulk matrix dimensions are inconsistent")
    counts_path = TABLE_DIR / f"{dataset}_classical_monocyte_pseudobulk_counts.tsv.gz"
    coldata_path = TABLE_DIR / f"{dataset}_classical_monocyte_pseudobulk_coldata.tsv"
    count_frame = pd.DataFrame(counts, index=genes, columns=included["donor_id"].astype(str))
    count_frame.index.name = "gene"
    write_tsv(count_frame, counts_path, index=True)
    write_tsv(included, coldata_path)
    if TARGET_GENE not in count_frame.index:
        raise RuntimeError(f"STOP: {TARGET_GENE} absent from {dataset} pseudobulk count matrix")
    kcne1 = count_frame.loc[TARGET_GENE].to_numpy(dtype=np.int64)
    library_sizes = counts.sum(axis=0)
    per_donor = included.loc[:, ["donor_id", "disease_group", "n_cells"]].copy()
    per_donor["KCNE1_raw_count"] = kcne1
    per_donor["library_size"] = library_sizes
    per_donor["KCNE1_CPM"] = kcne1 / library_sizes * 1_000_000
    per_donor["KCNE1_log2CPM_plus1"] = np.log2(per_donor["KCNE1_CPM"] + 1.0)
    per_donor_path = TABLE_DIR / f"{dataset}_KCNE1_pseudobulk_by_donor.tsv"
    write_tsv(per_donor, per_donor_path)
    audit = {
        "dataset": dataset,
        "n_eligible_donors": int(len(included)),
        "eligible_donors_by_group": observed,
        "min_cells_per_donor": MIN_CELLS_PER_DONOR,
        "n_tested_genes_before_filter": int(len(genes)),
        "kcne1_nonzero_donors": int((kcne1 > 0).sum()),
        "all_donor_cell_counts": coldata.to_dict(orient="records"),
    }
    return counts_path, coldata_path, per_donor_path, audit


if __name__=='__main__':
    ensure_directories()
    build_gse249513_streaming_pseudobulk()
    matrix,genes,obs,audit=build_gse264196()
    construct_pseudobulk('GSE264196',matrix,genes,obs)
