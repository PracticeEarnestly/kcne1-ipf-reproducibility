#!/usr/bin/env python3
"""Aggregate accepted marker-guided monocyte states after doublet exclusion."""

from __future__ import annotations

import argparse
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from anndata.io import read_elem
from scipy import sparse


STATES = ["Classical_Monocyte", "Intermediate_Monocyte", "Nonclassical_Monocyte"]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--h5ad", required=True, type=Path)
    parser.add_argument("--annotation", required=True, type=Path)
    parser.add_argument("--doublets", required=True, type=Path)
    parser.add_argument("--clinical", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--block-rows", type=int, default=4096)
    parser.add_argument("--minimum-cells", type=int, default=10)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    annotation = pd.read_parquet(args.annotation)
    calls = pd.read_parquet(args.doublets).reindex(annotation.index)
    if calls["predicted_doublet"].isna().any():
        raise ValueError("Doublet calls do not cover every manual-annotation cell")
    with h5py.File(args.h5ad, "r") as handle:
        obs = read_elem(handle["obs"])
        var = read_elem(handle["var"])
        if not obs.index.equals(annotation.index):
            raise ValueError("Manual annotation rows do not exactly match monocyte H5AD cells")
        for field in ("gsm", "patient_id", "disease_group"):
            if not obs[field].astype(str).equals(calls[field].astype(str)):
                raise ValueError(f"Doublet calls and annotation disagree for {field}")
        counts_group = handle["layers/counts"]
        shape = tuple(int(x) for x in counts_group.attrs["shape"])

        use_before_doublet = annotation["manual_celltype_v2"].isin(STATES) & ~annotation["cell_excluded"].astype(bool)
        use = use_before_doublet & ~calls["predicted_doublet"].astype(bool)
        patient = annotation["patient_id"].astype(str)
        state = annotation["manual_celltype_v2"].astype(str)
        library = pd.Series(np.where(use, patient + "__" + state, pd.NA), index=annotation.index, dtype="string")
        libraries = pd.Index(pd.unique(library.dropna()), name="sample")
        lib_code = pd.Categorical(library, categories=libraries).codes

        gene_symbols = pd.Index(var.index.astype(str), name="gene_symbol")
        aggregated = np.zeros((len(libraries), len(gene_symbols)), dtype=np.int64)
        data = counts_group["data"]
        indices = counts_group["indices"]
        indptr = counts_group["indptr"]
        for start in range(0, shape[0], args.block_rows):
            end = min(start + args.block_rows, shape[0])
            ptr = indptr[start : end + 1].astype(np.int64)
            lo, hi = int(ptr[0]), int(ptr[-1])
            block = sparse.csr_matrix(
                (data[lo:hi], indices[lo:hi], ptr - lo),
                shape=(end - start, shape[1]),
            )
            codes = lib_code[start:end]
            for code in np.unique(codes[codes >= 0]):
                aggregated[code] += np.asarray(block[codes == code].sum(axis=0)).ravel().astype(np.int64)

    split = libraries.to_series().str.rsplit("__", n=1, expand=True)
    split.columns = ["patient_id", "cell_state"]
    split.index = libraries
    cell_n = pd.crosstab(patient[use], state[use]).stack().rename("n_cells")
    cell_n.index.names = ["patient_id", "cell_state"]
    cell_n_before = pd.crosstab(patient[use_before_doublet], state[use_before_doublet]).stack().rename("n_cells_pre_doublet")
    cell_n_before.index.names = ["patient_id", "cell_state"]
    split["n_cells"] = [int(cell_n.get((r.patient_id, r.cell_state), 0)) for r in split.itertuples()]
    split["n_cells_pre_doublet"] = [int(cell_n_before.get((r.patient_id, r.cell_state), 0)) for r in split.itertuples()]
    split["n_predicted_doublets"] = split["n_cells_pre_doublet"] - split["n_cells"]
    split["library_size"] = aggregated.sum(axis=1)

    clinical = pd.read_csv(args.clinical, sep="\t", dtype={"patient_id": str}).drop_duplicates("patient_id").set_index("patient_id")
    split = split.join(clinical[["gsm", "disease_group", "age_years", "sex"]], on="patient_id")
    split["disease"] = np.where(split["disease_group"].eq("Control"), "Control", "IPF")
    split["eligible_minimum_cells"] = split["n_cells"] >= args.minimum_cells
    if split[["age_years", "sex", "disease"]].isna().any().any():
        raise ValueError("Missing clinical covariates in monocyte libraries")

    pd.DataFrame(aggregated.T, index=gene_symbols, columns=libraries).to_csv(
        args.outdir / "manual_monocyte_state_raw_counts.tsv.gz", sep="\t", compression="gzip"
    )
    split.reset_index().to_csv(args.outdir / "manual_monocyte_state_coldata.tsv", sep="\t", index=False)
    summary = split.groupby(["cell_state", "disease"], observed=True).agg(
        libraries=("patient_id", "size"),
        eligible_libraries=("eligible_minimum_cells", "sum"),
        total_cells=("n_cells", "sum"),
        predicted_doublets=("n_predicted_doublets", "sum"),
        minimum_cells=("n_cells", "min"),
        median_cells=("n_cells", "median"),
    ).reset_index()
    summary.to_csv(args.outdir / "manual_monocyte_state_build_summary.tsv", sep="\t", index=False)
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
