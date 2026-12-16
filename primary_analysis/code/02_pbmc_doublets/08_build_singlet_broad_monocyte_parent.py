#!/usr/bin/env python3
"""Aggregate the accepted broad-monocyte parent after doublet exclusion."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from anndata.io import read_elem
from scipy.sparse import csr_matrix


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--h5ad", required=True, type=Path)
    parser.add_argument("--doublets", required=True, type=Path)
    parser.add_argument("--metadata", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--block-rows", type=int, default=2048)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    calls = pd.read_parquet(args.doublets)
    metadata = pd.read_csv(args.metadata, sep="\t", dtype={"patient_id": str})
    metadata = metadata.loc[metadata["tag"].eq("classical")].copy()
    metadata = metadata.drop_duplicates("patient_id").set_index("patient_id")
    donor_order = metadata.index.tolist()
    if len(donor_order) != 38 or metadata[["gsm", "disease_group", "age", "sex"]].isna().any().any():
        raise ValueError("Invalid 38-donor metadata")

    with h5py.File(args.h5ad, "r") as handle:
        obs = read_elem(handle["obs"])
        var = read_elem(handle["var"])
        genes = pd.Index(var.index.astype(str), name="gene")
        labels = obs["cell_type"].astype(str)
        if set(labels.unique()) != {"Classical_Monocyte", "NonClassical_Monocyte"}:
            raise ValueError("Unexpected broad-monocyte parent labels")
        aligned = calls.reindex(obs.index)
        if aligned["predicted_doublet"].isna().any():
            raise ValueError("Doublet calls do not cover broad-monocyte cells")
        for field in ("gsm", "patient_id", "disease_group"):
            if not obs[field].astype(str).equals(aligned[field].astype(str)):
                raise ValueError(f"Doublet calls and monocyte H5AD disagree for {field}")
        singlet = ~aligned["predicted_doublet"].astype(bool).to_numpy()
        donors = obs["patient_id"].astype(str)
        donor_code = pd.Categorical(donors, categories=donor_order).codes
        if np.any(donor_code < 0):
            raise ValueError("Unmapped donor identifiers")

        raw = handle["layers/counts"]
        shape = tuple(int(value) for value in raw.attrs["shape"])
        aggregate = np.zeros((len(donor_order), len(genes)), dtype=np.int64)
        for start in range(0, len(obs), args.block_rows):
            stop = min(start + args.block_rows, len(obs))
            ptr = raw["indptr"][start : stop + 1].astype(np.int64)
            lo, hi = int(ptr[0]), int(ptr[-1])
            block = csr_matrix(
                (raw["data"][lo:hi], raw["indices"][lo:hi], ptr - lo),
                shape=(stop - start, len(genes)),
            )
            block_singlet = singlet[start:stop]
            block_codes = donor_code[start:stop]
            for code in np.unique(block_codes[block_singlet]):
                take = block_singlet & (block_codes == code)
                aggregate[code] += np.asarray(block[take].sum(axis=0)).ravel().astype(np.int64)

    pre_cell_counts = np.bincount(donor_code, minlength=len(donor_order))
    cell_counts = np.bincount(donor_code[singlet], minlength=len(donor_order))
    if np.any(cell_counts < 10):
        raise ValueError("At least one donor has fewer than 10 singlet broad-monocyte cells")
    keep = (aggregate > 0).sum(axis=0) >= 9
    pd.DataFrame(aggregate[:, keep].T, index=genes[keep], columns=donor_order).to_csv(
        args.outdir / "broad_monocytes_counts.tsv.gz", sep="\t", compression="gzip"
    )

    coldata = metadata[["gsm", "disease_group", "age", "sex"]].copy()
    coldata["n_cells_pre_doublet"] = pre_cell_counts
    coldata["n_predicted_doublets"] = pre_cell_counts - cell_counts
    coldata["n_cells"] = cell_counts
    coldata["total_library_UMI"] = aggregate.sum(axis=1)
    kcne1 = genes.get_loc("KCNE1")
    coldata["KCNE1_total_UMI"] = aggregate[:, kcne1]
    coldata["KCNE1_CPM"] = 1e6 * coldata["KCNE1_total_UMI"] / coldata["total_library_UMI"]
    coldata["KCNE1_log2CPM"] = np.log2(coldata["KCNE1_CPM"] + 1)
    coldata.insert(0, "patient_id", coldata.index)
    coldata.to_csv(args.outdir / "broad_monocytes_coldata.tsv", sep="\t", index=False)
    coldata[[
        "gsm", "KCNE1_total_UMI", "total_library_UMI", "n_cells",
        "KCNE1_CPM", "KCNE1_log2CPM", "disease_group", "patient_id",
    ]].to_csv(args.outdir / "Figure1E_broad_monocytes_subject_values.tsv", sep="\t", index=False)

    summary = {
        "status": "PASS",
        "cells_before_doublet_filter": int(len(obs)),
        "predicted_doublets": int((~singlet).sum()),
        "cells_after_doublet_filter": int(singlet.sum()),
        "broad_classical_singlets": int(((labels == "Classical_Monocyte").to_numpy() & singlet).sum()),
        "broad_nonclassical_singlets": int(((labels == "NonClassical_Monocyte").to_numpy() & singlet).sum()),
        "donors": len(donor_order),
        "genes_after_filter": int(keep.sum()),
        "minimum_cells_per_donor": int(cell_counts.min()),
        "maximum_cells_per_donor": int(cell_counts.max()),
        "KCNE1_positive_donors": int((coldata["KCNE1_total_UMI"] > 0).sum()),
    }
    (args.outdir / "aggregation_qa.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
