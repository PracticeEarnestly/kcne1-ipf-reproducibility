#!/usr/bin/env python3
"""Call GSE233844 doublets independently within each Cell Ranger library."""

from __future__ import annotations

import argparse
import gzip
import json
import math
from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import omicverse as ov
import pandas as pd
from scipy import sparse


RECOVERED_CELLS = np.array([500, 1000, 2000, 3000, 4000, 5000, 6000, 7000, 8000, 9000, 10000])
MULTIPLET_RATES = np.array([0.004, 0.008, 0.016, 0.023, 0.031, 0.039, 0.046, 0.054, 0.061, 0.069, 0.076])


def expected_rate(n_filtered_barcodes: int) -> float:
    """Interpolate the 10x 5-prime empirical multiplet table by recovered cells."""
    return float(np.interp(n_filtered_barcodes, RECOVERED_CELLS, MULTIPLET_RATES))


def count_gzip_lines(path: Path) -> int:
    with gzip.open(path, "rt") as handle:
        return sum(1 for _ in handle)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--h5ad", required=True, type=Path)
    parser.add_argument("--matrix-dir", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    ov.settings.mode = "cpu"
    backed = ad.read_h5ad(args.h5ad, backed="r")
    required = {"gsm", "sample_prefix", "disease_group", "patient_id", "total_counts", "n_genes_by_counts"}
    missing = required.difference(backed.obs.columns)
    if missing:
        raise ValueError(f"Missing required obs columns: {sorted(missing)}")
    if backed.raw is not None or list(backed.layers.keys()):
        raise ValueError("Expected raw sparse UMI counts in X with no layers/raw")
    # A backed H5AD exposes a CSRDataset rather than a scipy sparse matrix.
    # Validate sparsity and integer-valued counts after each sample is
    # materialized, avoiding densification of the full cohort.

    calls: list[pd.DataFrame] = []
    summaries: list[dict[str, object]] = []
    plot_payload: list[tuple[str, np.ndarray, np.ndarray, float]] = []
    for gsm in sorted(backed.obs["gsm"].astype(str).unique()):
        mask = backed.obs["gsm"].astype(str).to_numpy() == gsm
        indices = np.flatnonzero(mask)
        sample = backed[indices, :].to_memory()
        if sample.n_obs < 500:
            raise ValueError(f"{gsm}: fewer than 500 post-QC cells")
        if not sparse.issparse(sample.X):
            raise ValueError(f"{gsm}: in-memory X is not sparse")
        if sample.X.data.size and (
            np.any(sample.X.data < 0)
            or not np.all(np.isfinite(sample.X.data))
            or not np.allclose(sample.X.data, np.rint(sample.X.data))
        ):
            raise ValueError(f"{gsm}: X is not nonnegative integer-valued UMI counts")

        barcode_files = list(args.matrix_dir.glob(f"{gsm}_*_barcodes.tsv.gz"))
        if len(barcode_files) != 1:
            raise ValueError(f"{gsm}: expected one barcode file, found {len(barcode_files)}")
        n_filtered = count_gzip_lines(barcode_files[0])
        rate = expected_rate(n_filtered)
        print(
            f"sample_start\t{gsm}\tpostqc={sample.n_obs}\tfiltered_barcodes={n_filtered}"
            f"\texpected_rate={rate:.5f}",
            flush=True,
        )
        ov.pp.scrublet(
            sample,
            expected_doublet_rate=rate,
            sim_doublet_ratio=2.0,
            n_prin_comps=30,
            threshold=None,
            random_state=args.seed,
            use_gpu=False,
            verbose=True,
        )
        if not {"doublet_score", "predicted_doublet"}.issubset(sample.obs.columns):
            raise RuntimeError(f"{gsm}: Scrublet did not return required cell-level results")
        threshold = float(sample.uns["scrublet"]["threshold"])
        sim_scores = np.asarray(sample.uns["scrublet"]["doublet_scores_sim"], dtype=float)
        obs_scores = sample.obs["doublet_score"].to_numpy(dtype=float)
        predicted = sample.obs["predicted_doublet"].to_numpy(dtype=bool)
        if not math.isfinite(threshold) or not (0 < threshold < 1):
            raise RuntimeError(f"{gsm}: invalid automatic Scrublet threshold {threshold}")
        if not np.isfinite(obs_scores).all() or not np.isfinite(sim_scores).all():
            raise RuntimeError(f"{gsm}: non-finite Scrublet scores")

        detected_rate = float(predicted.mean())
        detectable_fraction = float((sim_scores > threshold).mean())
        qc_flags: list[str] = []
        if detected_rate == 0:
            qc_flags.append("zero_detected_doublets")
        if detected_rate > 0.15:
            qc_flags.append("detected_rate_gt_15pct")
        if detectable_fraction < 0.05:
            qc_flags.append("simulated_detectable_fraction_lt_5pct")
        if threshold >= float(np.quantile(sim_scores, 0.995)):
            qc_flags.append("threshold_at_extreme_simulated_tail")
        qc_status = "PASS" if not qc_flags else "REVIEW"

        frame = pd.DataFrame(
            {
                "cell_id": sample.obs_names.astype(str),
                "gsm": gsm,
                "sample_prefix": sample.obs["sample_prefix"].astype(str).to_numpy(),
                "patient_id": sample.obs["patient_id"].astype(str).to_numpy(),
                "disease_group": sample.obs["disease_group"].astype(str).to_numpy(),
                "n_genes_by_counts": sample.obs["n_genes_by_counts"].to_numpy(),
                "total_counts": sample.obs["total_counts"].to_numpy(),
                "doublet_score": obs_scores,
                "predicted_doublet": predicted,
                "expected_doublet_rate": rate,
                "automatic_threshold": threshold,
            }
        ).set_index("cell_id")
        calls.append(frame)
        summaries.append(
            {
                "gsm": gsm,
                "sample_prefix": frame["sample_prefix"].iloc[0],
                "patient_id": frame["patient_id"].iloc[0],
                "disease_group": frame["disease_group"].iloc[0],
                "filtered_barcodes": n_filtered,
                "postQC_cells": sample.n_obs,
                "expected_doublet_rate": rate,
                "automatic_threshold": threshold,
                "predicted_doublets": int(predicted.sum()),
                "detected_doublet_rate": detected_rate,
                "simulated_detectable_fraction": detectable_fraction,
                "observed_score_median": float(np.median(obs_scores)),
                "observed_score_q95": float(np.quantile(obs_scores, 0.95)),
                "observed_score_max": float(obs_scores.max()),
                "qc_status": qc_status,
                "qc_flags": ";".join(qc_flags),
            }
        )
        plot_payload.append((gsm, obs_scores, sim_scores, threshold))
        print(
            f"sample_done\t{gsm}\tpredicted={predicted.sum()}\tdetected_rate={detected_rate:.5f}"
            f"\tthreshold={threshold:.5f}\tqc={qc_status}",
            flush=True,
        )

    backed.file.close()
    call_table = pd.concat(calls, axis=0)
    if call_table.index.duplicated().any():
        raise ValueError("Duplicate cell identifiers in doublet calls")
    if len(call_table) != 161825:
        raise ValueError(f"Expected 161,825 post-QC cells, found {len(call_table)}")
    summary = pd.DataFrame(summaries).sort_values("gsm")
    if len(summary) != 38:
        raise ValueError(f"Expected 38 samples, found {len(summary)}")

    call_table.to_parquet(args.outdir / "GSE233844_doublet_calls.parquet")
    summary.to_csv(args.outdir / "GSE233844_doublet_summary_by_sample.tsv", sep="\t", index=False)
    group_summary = call_table.groupby("disease_group", observed=True).agg(
        postQC_cells=("predicted_doublet", "size"),
        predicted_doublets=("predicted_doublet", "sum"),
        median_doublet_score=("doublet_score", "median"),
    )
    group_summary["detected_doublet_rate"] = group_summary["predicted_doublets"] / group_summary["postQC_cells"]
    group_summary["retained_singlets"] = group_summary["postQC_cells"] - group_summary["predicted_doublets"]
    group_summary.reset_index().to_csv(
        args.outdir / "GSE233844_doublet_summary_by_group.tsv", sep="\t", index=False
    )

    fig, axes = plt.subplots(5, 8, figsize=(16, 10.5), sharex=True, sharey=True)
    bins = np.linspace(0, max(0.55, max(max(x[1].max(), x[2].max()) for x in plot_payload)), 55)
    for ax, (gsm, observed, simulated, threshold) in zip(axes.flat, plot_payload):
        ax.hist(simulated, bins=bins, density=True, alpha=0.35, color="#A6A6A6", label="simulated")
        ax.hist(observed, bins=bins, density=True, alpha=0.72, color="#2C7FB8", label="observed")
        ax.axvline(threshold, color="#D95F02", lw=1.0, ls="--")
        ax.set_title(gsm.replace("GSM743", ""), fontsize=8)
        ax.tick_params(labelsize=6, length=2)
    for ax in axes.flat[len(plot_payload):]:
        ax.axis("off")
    axes.flat[0].legend(frameon=False, fontsize=7, loc="upper right")
    fig.supxlabel("Scrublet doublet score", fontsize=10)
    fig.supylabel("Density", fontsize=10)
    fig.suptitle("GSE233844 sample-wise doublet score distributions", fontsize=12, y=0.995)
    fig.tight_layout(rect=(0.02, 0.02, 1, 0.98))
    fig.savefig(args.outdir / "GSE233844_doublet_score_QA.png", dpi=300, bbox_inches="tight")
    fig.savefig(args.outdir / "GSE233844_doublet_score_QA.svg", bbox_inches="tight")
    plt.close(fig)

    metadata = {
        "status": "PASS" if (summary["qc_status"] == "PASS").all() else "PASS_WITH_REVIEW_FLAGS",
        "input_h5ad": str(args.h5ad.resolve()),
        "input_cells": int(len(call_table)),
        "samples": int(len(summary)),
        "algorithm": "OmicVerse 2.3.1 ov.pp.scrublet",
        "scope": "independent per GSM sample",
        "random_seed": args.seed,
        "expected_rate_source": "linear interpolation of the 10x Chromium 5-prime empirical recovered-cell multiplet table using each Cell Ranger filtered-barcode count",
        "threshold": "Scrublet automatic threshold_minimum per sample",
        "predicted_doublets": int(call_table["predicted_doublet"].sum()),
        "retained_singlets": int((~call_table["predicted_doublet"]).sum()),
        "detected_doublet_rate": float(call_table["predicted_doublet"].mean()),
        "review_flagged_samples": summary.loc[summary["qc_status"] != "PASS", "gsm"].tolist(),
        "boundary": "These computational calls are not identical to the source study's cluster-level removal of five doublet clusters.",
    }
    (args.outdir / "GSE233844_doublet_run_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print(json.dumps(metadata, indent=2), flush=True)


if __name__ == "__main__":
    main()
