#!/usr/bin/env python3
"""Fit age/sex-adjusted expression models for the R5 nominal top five.

The analysis is deliberately limited to the three user-selected mixed-blood
cohorts. GPL5175 and GPL11532 targets require an unambiguous platform mapping;
TOMM40L is therefore recorded as unavailable in those cohorts because the
available probe also maps to NR1I3. GSE33566 uses the existing genome-wide raw
array reanalysis.
"""
from __future__ import annotations

import argparse
import csv
import gzip
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm


GENES = ["TOLLIP", "RPUSD2", "ZNF672", "KCNE1", "TOMM40L"]
PROBES = {
    "GSE38958": {
        "TOLLIP": ["3358742"],
        "RPUSD2": ["3589997"],
        "ZNF672": ["2390489"],
        "KCNE1": ["3930212"],
        "TOMM40L": [],
    },
    "GSE93606": {
        "TOLLIP": ["7945620"],
        "RPUSD2": ["7982753"],
        "ZNF672": ["7911289"],
        "KCNE1": ["8070173"],
        "TOMM40L": [],
    },
}


def read_targets(path: Path, targets: set[str]) -> pd.DataFrame:
    values: dict[str, np.ndarray] = {}
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith("!series_matrix_table_begin"):
                break
        columns = next(csv.reader([next(handle)], delimiter="\t"))[1:]
        for line in handle:
            if line.startswith("!series_matrix_table_end"):
                break
            fields = next(csv.reader([line], delimiter="\t"))
            if fields[0] in targets:
                values[fields[0]] = pd.to_numeric(
                    pd.Series(fields[1:]), errors="coerce"
                ).to_numpy()
    return pd.DataFrame(values, index=columns)


def fit_targeted(dataset: str, root: Path) -> list[dict[str, object]]:
    folder = root / dataset
    metadata = pd.read_csv(folder / f"{dataset}_metadata.tsv", sep="\t").set_index("sample")
    mapping = PROBES[dataset]
    values = read_targets(
        folder / f"{dataset}_series_matrix.txt.gz",
        {probe for probes in mapping.values() for probe in probes},
    )
    assert set(metadata.index) == set(values.index) and metadata.index.is_unique
    metadata = metadata.loc[values.index]
    included = metadata.loc[
        metadata.group.isin(["Control", "IPF"])
        & metadata.baseline.astype(str).str.lower().eq("true")
        & metadata.age_numeric.notna()
        & metadata.sex_standard.isin(["Female", "Male"])
    ].copy()
    assert included.donor_id.is_unique
    design = pd.DataFrame(
        {
            "Intercept": 1.0,
            "age_centered": included.age_numeric - included.age_numeric.mean(),
            "male": included.sex_standard.eq("Male").astype(float),
            "IPF": included.group.eq("IPF").astype(float),
        },
        index=included.index,
    )
    assert np.linalg.matrix_rank(design) == 4

    rows: list[dict[str, object]] = []
    for gene in GENES:
        probes = mapping[gene]
        common = {
            "dataset": dataset,
            "compartment": "PBMC" if dataset == "GSE38958" else "whole blood",
            "gene": gene,
            "model": "OLS: expression ~ age + sex + IPF",
            "effect_scale": "difference in normalized log2 expression (IPF minus Control)",
            "n_IPF": int(included.group.eq("IPF").sum()),
            "n_control": int(included.group.eq("Control").sum()),
            "source": f"{dataset}_series_matrix.txt.gz",
        }
        if not probes:
            rows.append(
                common
                | {
                    "status": "NOT_EVALUABLE_AMBIGUOUS_PLATFORM_MAPPING",
                    "probe_ids": "",
                    "log2FC": np.nan,
                    "SE": np.nan,
                    "CI_low": np.nan,
                    "CI_high": np.nan,
                    "P": np.nan,
                    "BH_FDR_genomewide": np.nan,
                    "note": "Available TOMM40L probe also maps to NR1I3; no unambiguous target was used.",
                }
            )
            continue
        assert all(probe in values.columns for probe in probes)
        y = values.loc[included.index, probes].mean(axis=1, skipna=False)
        finite = np.isfinite(y)
        fit = sm.OLS(y[finite], design.loc[finite]).fit()
        low, high = fit.conf_int().loc["IPF"]
        rows.append(
            common
            | {
                "status": "EVALUABLE_TARGETED",
                "probe_ids": ";".join(probes),
                "log2FC": fit.params["IPF"],
                "SE": fit.bse["IPF"],
                "CI_low": low,
                "CI_high": high,
                "P": fit.pvalues["IPF"],
                "BH_FDR_genomewide": np.nan,
                "note": "All exact, unambiguous target probes were averaged before testing; no probe was selected by its result.",
            }
        )
    return rows


def read_gse33566(path: Path) -> list[dict[str, object]]:
    frame = pd.read_csv(path, sep="\t", compression="gzip")
    frame = frame.set_index("gene_symbol")
    rows: list[dict[str, object]] = []
    for gene in GENES:
        row = frame.loc[gene]
        rows.append(
            {
                "dataset": "GSE33566",
                "compartment": "whole blood",
                "gene": gene,
                "model": "limma: expression ~ age + sex + IPF",
                "effect_scale": "difference in normalized log2 expression (IPF minus Control)",
                "n_IPF": int(row.n_IPF),
                "n_control": int(row.n_Control),
                "source": path.name,
                "status": "EVALUABLE_GENOMEWIDE",
                "probe_ids": "",
                "log2FC": row.log2FC_IPF_minus_Control,
                "SE": row.SE_moderated,
                "CI_low": row.CI95_low,
                "CI_high": row.CI95_high,
                "P": row.P_value,
                "BH_FDR_genomewide": row.BH_FDR,
                "note": "All 123 raw arrays were normalized together; the adjusted model used 121 complete cases.",
            }
        )
    return rows


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--bulk-root", required=True, type=Path)
    parser.add_argument("--gse33566", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    rows = fit_targeted("GSE38958", args.bulk_root)
    rows.extend(read_gse33566(args.gse33566))
    rows.extend(fit_targeted("GSE93606", args.bulk_root))
    out = pd.DataFrame(rows)
    out["direction"] = np.where(
        out.log2FC > 0, "positive", np.where(out.log2FC < 0, "negative", "not evaluable")
    )
    out["nominal_P_lt_0.05"] = out.P < 0.05
    dataset_order = {"GSE38958": 0, "GSE33566": 1, "GSE93606": 2}
    gene_order = {gene: i for i, gene in enumerate(GENES)}
    out["_dataset"] = out.dataset.map(dataset_order)
    out["_gene"] = out.gene.map(gene_order)
    out = out.sort_values(["_dataset", "_gene"]).drop(columns=["_dataset", "_gene"])
    args.output.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.output, sep="\t", index=False)
    print(out[["dataset", "gene", "status", "log2FC", "P", "direction"]].to_string(index=False))


if __name__ == "__main__":
    main()
