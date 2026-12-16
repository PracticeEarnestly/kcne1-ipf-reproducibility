#!/usr/bin/env python3
"""Build donor-level all-PBMC pseudobulk counts after doublet exclusion."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from anndata.io import read_elem
from scipy import sparse


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--h5ad", required=True, type=Path)
    parser.add_argument("--doublets", required=True, type=Path)
    parser.add_argument("--clinical", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--block-rows", type=int, default=4096)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    calls = pd.read_parquet(args.doublets)
    if calls.index.duplicated().any() or "predicted_doublet" not in calls:
        raise ValueError("Invalid doublet-call table")

    with h5py.File(args.h5ad, "r") as handle:
        obs = read_elem(handle["obs"])
        var = read_elem(handle["var"])
        counts = handle["layers/counts"]
        shape = tuple(int(x) for x in counts.attrs["shape"])
        if shape != (len(obs), len(var)):
            raise ValueError(f"counts shape {shape} != obs/var {(len(obs), len(var))}")
        needed = {"patient_id", "gsm", "disease_group", "cell_type"}
        missing = needed.difference(obs.columns)
        if missing:
            raise ValueError(f"Missing obs fields: {sorted(missing)}")
        aligned = calls.reindex(obs.index)
        if aligned["predicted_doublet"].isna().any() or len(aligned) != len(obs):
            raise ValueError("Doublet calls do not cover every annotated PBMC cell")
        for field in ("gsm", "patient_id", "disease_group"):
            if not obs[field].astype(str).equals(aligned[field].astype(str)):
                raise ValueError(f"Doublet calls and H5AD disagree for {field}")
        singlet = ~aligned["predicted_doublet"].astype(bool).to_numpy()

        donor = obs["patient_id"].astype(str)
        donors = pd.Index(pd.unique(donor), name="patient_id")
        donor_code = pd.Categorical(donor, categories=donors).codes
        gene_ids = pd.Index(var.index.astype(str), name="gene_symbol")
        if gene_ids.has_duplicates:
            raise ValueError("H5AD var names are not unique")

        aggregated = np.zeros((len(donors), len(gene_ids)), dtype=np.int64)
        data = counts["data"]
        indices = counts["indices"]
        indptr = counts["indptr"]
        for start in range(0, shape[0], args.block_rows):
            end = min(start + args.block_rows, shape[0])
            ptr = indptr[start : end + 1].astype(np.int64)
            lo, hi = int(ptr[0]), int(ptr[-1])
            block = sparse.csr_matrix(
                (data[lo:hi], indices[lo:hi], ptr - lo),
                shape=(end - start, shape[1]),
            )
            block_singlet = singlet[start:end]
            block_codes = donor_code[start:end]
            for code in np.unique(block_codes[block_singlet]):
                take = block_singlet & (block_codes == code)
                aggregated[code] += np.asarray(block[take].sum(axis=0)).ravel().astype(np.int64)
            if start == 0 or end == shape[0] or (start // args.block_rows) % 10 == 0:
                print(f"aggregated_rows\t{end}\t{shape[0]}", flush=True)

    clinical = pd.read_csv(args.clinical, sep="\t", dtype={"patient_id": str, "gsm": str})
    clinical = clinical.drop_duplicates("patient_id").set_index("patient_id")
    absent = donors.difference(clinical.index)
    if len(absent):
        raise ValueError(f"Missing clinical metadata for donors: {absent.tolist()}")
    meta = clinical.loc[donors, ["gsm", "disease_group", "age_years", "sex"]].copy()
    meta["age_years"] = pd.to_numeric(meta["age_years"], errors="raise")
    meta["disease"] = np.where(meta["disease_group"].eq("Control"), "Control", "IPF")
    pre_cells = donor.value_counts().reindex(donors).astype(int)
    singlet_cells = pd.Series(donor.to_numpy()[singlet]).value_counts().reindex(donors, fill_value=0).astype(int)
    doublet_cells = pre_cells - singlet_cells
    meta["n_cells_pre_doublet"] = pre_cells.to_numpy()
    meta["n_predicted_doublets"] = doublet_cells.to_numpy()
    meta["n_cells"] = singlet_cells.to_numpy()
    meta["doublet_rate"] = meta["n_predicted_doublets"] / meta["n_cells_pre_doublet"]
    meta["library_size"] = aggregated.sum(axis=1)
    meta.insert(0, "patient_id", meta.index)

    if (meta["n_cells"] <= 0).any() or aggregated.sum() <= 0:
        raise ValueError("Empty singlet donor library")
    count_df = pd.DataFrame(aggregated.T, index=gene_ids, columns=donors)
    count_df.to_csv(args.outdir / "all_PBMC_donor_raw_counts.tsv.gz", sep="\t", compression="gzip")
    meta.to_csv(args.outdir / "all_PBMC_donor_coldata.tsv", sep="\t", index=False)

    singlet_obs = obs.loc[singlet].copy()
    composition = pd.crosstab(
        singlet_obs["patient_id"].astype(str), singlet_obs["cell_type"].astype(str)
    ).reindex(donors, fill_value=0)
    composition.index.name = "patient_id"
    composition.to_csv(args.outdir / "all_PBMC_broad_cell_counts.tsv", sep="\t")

    summary = {
        "cells_before_doublet_filter": int(len(obs)),
        "predicted_doublets": int((~singlet).sum()),
        "cells_after_doublet_filter": int(singlet.sum()),
        "detected_doublet_rate": float((~singlet).mean()),
        "genes": int(len(gene_ids)),
        "donors": int(len(donors)),
        "control_donors": int((meta["disease"] == "Control").sum()),
        "ipf_donors": int((meta["disease"] == "IPF").sum()),
        "total_umis_after_doublet_filter": int(aggregated.sum()),
        "minimum_singlet_cells_per_donor": int(meta["n_cells"].min()),
        "maximum_singlet_cells_per_donor": int(meta["n_cells"].max()),
    }
    pd.DataFrame([{"metric": key, "value": value} for key, value in summary.items()]).to_csv(
        args.outdir / "all_PBMC_build_summary.tsv", sep="\t", index=False
    )
    (args.outdir / "all_PBMC_build_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
