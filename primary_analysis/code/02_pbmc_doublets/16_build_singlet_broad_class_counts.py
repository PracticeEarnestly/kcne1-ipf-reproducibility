#!/usr/bin/env python3
"""Build original broad-class donor pseudobulks after sample-wise doublet filtering."""
from __future__ import annotations

import argparse
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from anndata.io import read_elem
from scipy import sparse


CLASS_MAP = {"Classical_Monocyte": "classical", "NonClassical_Monocyte": "nonclassical"}


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--h5ad", required=True, type=Path)
    p.add_argument("--doublets", required=True, type=Path)
    p.add_argument("--clinical", required=True, type=Path)
    p.add_argument("--outdir", required=True, type=Path)
    p.add_argument("--block-rows", type=int, default=4096)
    args = p.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    calls = pd.read_parquet(args.doublets)
    clinical = pd.read_csv(args.clinical, sep="\t", dtype={"patient_id": str}).drop_duplicates("patient_id").set_index("patient_id")
    metadata_rows = []
    with h5py.File(args.h5ad, "r") as handle:
        obs = read_elem(handle["obs"])
        var = read_elem(handle["var"])
        if not obs.index.isin(calls.index).all():
            raise ValueError("Doublet calls do not cover the broad-annotation object")
        singlet = ~calls.loc[obs.index, "predicted_doublet"].astype(bool)
        counts_group = handle["layers/counts"]
        shape = tuple(int(x) for x in counts_group.attrs["shape"])
        genes = pd.Index(var.index.astype(str), name="gene_symbol")

        for cell_type, tag in CLASS_MAP.items():
            use = singlet & obs["cell_type"].astype(str).eq(cell_type)
            donor = obs["patient_id"].astype(str)
            donors = pd.Index(pd.unique(donor[use]), name="patient_id")
            codes = pd.Categorical(pd.Series(np.where(use, donor, pd.NA), index=obs.index, dtype="string"), categories=donors).codes
            aggregated = np.zeros((len(donors), len(genes)), dtype=np.int64)
            data, indices, indptr = counts_group["data"], counts_group["indices"], counts_group["indptr"]
            for start in range(0, shape[0], args.block_rows):
                end = min(start + args.block_rows, shape[0])
                ptr = indptr[start:end + 1].astype(np.int64)
                lo, hi = int(ptr[0]), int(ptr[-1])
                block = sparse.csr_matrix((data[lo:hi], indices[lo:hi], ptr - lo), shape=(end - start, shape[1]))
                block_codes = codes[start:end]
                for code in np.unique(block_codes[block_codes >= 0]):
                    aggregated[code] += np.asarray(block[block_codes == code].sum(axis=0)).ravel().astype(np.int64)
            cell_counts = donor[use].value_counts().reindex(donors).astype(int)
            keep_donor = cell_counts.ge(10)
            donors = donors[keep_donor.to_numpy()]
            aggregated = aggregated[keep_donor.to_numpy()]
            min_nonzero = max(3, int(0.25 * len(donors)))
            gene_keep = (aggregated > 0).sum(axis=0) >= min_nonzero
            pd.DataFrame(aggregated[:, gene_keep].T, index=genes[gene_keep], columns=donors).to_csv(
                args.outdir / f"round6_pbmc_counts_{tag}.tsv.gz", sep="\t", compression="gzip"
            )
            for patient_id, n_cells in cell_counts.loc[donors].items():
                row = clinical.loc[str(patient_id)]
                metadata_rows.append({
                    "patient_id": str(patient_id), "disease_group": row.disease_group,
                    "age": float(row.age_years), "sex": row.sex, "tag": tag, "n_cells": int(n_cells),
                })
            print(tag, len(donors), int(cell_counts.loc[donors].sum()), int(gene_keep.sum()))
    pd.DataFrame(metadata_rows).to_csv(args.outdir / "round6_pbmc_donor_metadata.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
