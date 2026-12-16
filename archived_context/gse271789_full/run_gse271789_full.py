#!/usr/bin/env python3
"""Approved GSE271789 full-PBMC KCNE1 donor pseudobulk analysis."""
from __future__ import annotations

import gzip
import os
import hashlib
import json
import subprocess
import zipfile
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
REQUIRED = ["CD14", "LYZ"]
CLASSICAL = ["FCN1", "S100A8", "S100A9"]
MONOCYTE = ["LST1", "TYROBP", "CTSS", "LILRB1"]
GATE = "CD14>0 & LYZ>0 & any(FCN1,S100A8,S100A9)>0 & any(LST1,TYROBP,CTSS,LILRB1)>0"
CHICAGO_LANES = {
    "GSM8385341": {"label": "D10", "demux": "D10", "donors": ["IPFC1", "IPFC2"]},
    "GSM8385346": {"label": "F11", "demux": "F11", "donors": ["IPFC5", "IPFC6"]},
    "GSM8385348": {"label": "H10", "demux": "H10", "donors": ["IPFC3", "IPFC4"]},
    "GSM8385349": {"label": "H11", "demux": "H11", "donors": ["IPFC7", "IPFC8"]},
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def parse_soft(path: Path) -> list[dict]:
    records, rec = [], None
    with gzip.open(path, "rt") as handle:
        for raw in handle:
            line = raw.rstrip("\n")
            if line.startswith("^SAMPLE = "):
                if rec is not None:
                    records.append(rec)
                rec = {"gsm": line.split(" = ", 1)[1], "chars": []}
            elif rec is not None and line.startswith("!Sample_title = "):
                rec["title"] = line.split(" = ", 1)[1]
            elif rec is not None and line.startswith("!Sample_characteristics_ch1 = "):
                rec["chars"].append(line.split(" = ", 1)[1])
    if rec is not None:
        records.append(rec)
    for rec in records:
        rec["characteristics"] = {}
        for item in rec.pop("chars"):
            if ": " in item:
                key, value = item.split(": ", 1)
                rec["characteristics"][key] = value
    return records


def matrix_paths(gsm: str, label: str) -> dict[str, Path]:
    prefix = f"{gsm}_{label}"
    return {key: SOURCE_DIR / f"{prefix}_{suffix}" for key, suffix in {
        "barcodes": "barcodes.tsv.gz", "features": "features.tsv.gz", "matrix": "matrix.mtx.gz"}.items()}


def read_features(path: Path) -> pd.DataFrame:
    table = pd.read_csv(path, sep="\t", header=None, compression="gzip", dtype=str)
    if table.shape[1] < 3:
        raise RuntimeError(f"STOP: invalid feature table: {path}")
    return pd.DataFrame({"gene_id": table.iloc[:, 0], "gene_symbol": table.iloc[:, 1], "feature_type": table.iloc[:, 2]})


def marker_gate(counts: sp.csr_matrix, features: pd.DataFrame) -> np.ndarray:
    symbols = features["gene_symbol"].to_numpy()
    lookup = {}
    for gene in REQUIRED + CLASSICAL + MONOCYTE + ["KCNE1"]:
        hits = np.flatnonzero(symbols == gene)
        if len(hits) != 1:
            raise RuntimeError(f"STOP: expected exactly one {gene}, found {len(hits)}")
        lookup[gene] = int(hits[0])
    values = counts[[lookup[g] for g in REQUIRED + CLASSICAL + MONOCYTE], :].toarray()
    return ((values[0] > 0) & (values[1] > 0) & (values[2:5] > 0).any(axis=0) & (values[5:] > 0).any(axis=0))


def source_rows_for(paths: dict[str, Path], **metadata: str) -> list[dict]:
    return [{**metadata, "file_kind": kind, "path": str(path), "bytes": path.stat().st_size, "sha256": sha256(path)} for kind, path in paths.items()]


def run_r(rscript: str, script: Path, arguments: list[Path], log: Path) -> None:
    command = [rscript, str(script), *map(str, arguments)]
    proc = subprocess.run(command, text=True, capture_output=True)
    log.write_text("command: " + " ".join(command) + "\n\nstdout:\n" + proc.stdout + "\n\nstderr:\n" + proc.stderr)
    if proc.returncode != 0:
        raise RuntimeError(f"STOP: R model failed; see {log}")


def main() -> None:
    task = json.loads((CODE_DIR / "analysis_config.json").read_text())
    # Historical workflow approval metadata is not part of the scientific algorithm.
    # The scaffold contains a pending QA placeholder; only a completed summary is an output conflict.
    if (RUN_DIR / "tables" / "KCNE1_GSE271789_full_pbmc_summary.tsv").exists():
        raise RuntimeError("STOP: final output already exists; refusing overwrite")
    for name in ["objects", "tables", "figures", "qa", "logs", "manifests", "inputs"]:
        (RUN_DIR / name).mkdir(exist_ok=True)

    soft_path = SOURCE_DIR / "GSE271789_family.soft.gz"
    demux_path = SOURCE_DIR / "GSE271789_demuxlet-outputs.zip"
    if not soft_path.is_file() or not demux_path.is_file():
        raise RuntimeError("STOP: missing official SOFT metadata or demuxlet ZIP")
    records = parse_soft(soft_path)
    pbmc = [r for r in records if r["characteristics"].get("tissue") == "PBMC"]
    record_by_gsm = {r["gsm"]: r for r in pbmc}

    singleton_records = []
    for rec in pbmc:
        meta = rec["characteristics"]
        site, disease = meta.get("cohort"), meta.get("disease (singleton or multiplexed)")
        if site in {"Mexico City", "New Haven"} and disease in {"Control", "IPF"}:
            label = rec["title"].split(",", 1)[0].strip()
            singleton_records.append({"gsm": rec["gsm"], "donor": label, "group": disease, "site": site, "matrix_label": label, "source_type": "singleton"})
    singleton_records = sorted(singleton_records, key=lambda x: x["gsm"])
    singleton_sizes = pd.Series([x["group"] for x in singleton_records]).value_counts().to_dict()
    if len(singleton_records) != 30 or singleton_sizes != {"Control": 15, "IPF": 15}:
        raise RuntimeError(f"STOP: unexpected singleton metadata mapping: n={len(singleton_records)}, groups={singleton_sizes}")

    chicago_records = []
    for gsm, lane in CHICAGO_LANES.items():
        rec = record_by_gsm.get(gsm)
        if rec is None:
            raise RuntimeError(f"STOP: Chicago lane absent from SOFT: {gsm}")
        meta = rec["characteristics"]
        deposited = [x.strip() for x in meta.get("samples multiplexed_(chicago_only)", "").split(",")]
        disease = [x.strip() for x in meta.get("disease (singleton or multiplexed)", "").split(",")]
        if meta.get("cohort") != "Chicago" or deposited != lane["donors"] or set(disease) != {"IPF"}:
            raise RuntimeError(f"STOP: Chicago SOFT mapping mismatch for {gsm}: {deposited}, {disease}")
        chicago_records.append({"gsm": gsm, **lane, "site": "Chicago", "group": "IPF", "source_type": "demuxlet_singlet"})

    source_rows = [{"gsm": "GSE271789", "donor": "series_metadata", "group": "NA", "site": "NA", "file_kind": "soft", "path": str(soft_path), "bytes": soft_path.stat().st_size, "sha256": sha256(soft_path)},
                   {"gsm": "GSE271789", "donor": "chicago_demuxlet", "group": "NA", "site": "Chicago", "file_kind": "demuxlet_zip", "path": str(demux_path), "bytes": demux_path.stat().st_size, "sha256": sha256(demux_path)}]
    vectors, donor_rows, reference_features = [], [], None
    for rec in singleton_records:
        paths = matrix_paths(rec["gsm"], rec["matrix_label"])
        if any(not p.is_file() for p in paths.values()):
            raise RuntimeError(f"STOP: missing matrix triplet for {rec['donor']}")
        features = read_features(paths["features"])
        barcodes = pd.read_csv(paths["barcodes"], header=None, compression="gzip", dtype=str).iloc[:, 0]
        with gzip.open(paths["matrix"], "rb") as handle:
            counts = scipy.io.mmread(handle).tocsr()
        if counts.shape != (len(features), len(barcodes)):
            raise RuntimeError(f"STOP: matrix dimension mismatch for {rec['donor']}: {counts.shape}")
        if reference_features is None:
            reference_features = features
        elif not reference_features.equals(features):
            raise RuntimeError(f"STOP: feature order mismatch for {rec['donor']}")
        selected = marker_gate(counts, features)
        n_selected = int(selected.sum())
        donor_rows.append({**rec, "n_deposited_filtered_cells": int(counts.shape[1]), "n_marker_gated_cells": n_selected, "n_demuxlet_singlets": n_selected, "passes_cell_threshold": n_selected >= MIN_CELLS, "marker_gate": GATE})
        if n_selected >= MIN_CELLS:
            vectors.append(np.asarray(counts[:, selected].sum(axis=1)).ravel().astype(np.int64))
        source_rows.extend(source_rows_for(paths, gsm=rec["gsm"], donor=rec["donor"], group=rec["group"], site=rec["site"]))

    with zipfile.ZipFile(demux_path) as archive:
        for lane in chicago_records:
            paths = matrix_paths(lane["gsm"], lane["label"])
            if any(not p.is_file() for p in paths.values()):
                raise RuntimeError(f"STOP: missing matrix triplet for Chicago {lane['demux']}")
            features = read_features(paths["features"])
            barcodes = pd.read_csv(paths["barcodes"], header=None, compression="gzip", dtype=str).iloc[:, 0]
            with gzip.open(paths["matrix"], "rb") as handle:
                counts = scipy.io.mmread(handle).tocsr()
            if counts.shape != (len(features), len(barcodes)):
                raise RuntimeError(f"STOP: matrix dimension mismatch for Chicago {lane['demux']}: {counts.shape}")
            if reference_features is None or not reference_features.equals(features):
                raise RuntimeError(f"STOP: feature order mismatch for Chicago {lane['demux']}")
            demux_member = f"demuxlet-outputs/{lane['demux']}-demuxlet.best"
            with archive.open(demux_member) as handle:
                demux = pd.read_csv(handle, sep="\t", dtype=str)
            required_columns = {"BARCODE", "DROPLET.TYPE", "SNG.BEST.GUESS"}
            if not required_columns.issubset(demux.columns) or demux.BARCODE.duplicated().any():
                raise RuntimeError(f"STOP: invalid demuxlet table for {lane['demux']}")
            demux = demux.loc[(demux["DROPLET.TYPE"] == "SNG") & demux["SNG.BEST.GUESS"].isin(lane["donors"]), ["BARCODE", "SNG.BEST.GUESS"]].set_index("BARCODE")
            assignments = barcodes.map(demux["SNG.BEST.GUESS"])
            if assignments.notna().sum() == 0:
                raise RuntimeError(f"STOP: no demuxlet barcode overlap for {lane['demux']}")
            selected = marker_gate(counts, features)
            for donor in lane["donors"]:
                selected_donor = selected & assignments.eq(donor).to_numpy()
                n_selected = int(selected_donor.sum())
                donor_rows.append({"gsm": lane["gsm"], "donor": donor, "group": "IPF", "site": "Chicago", "matrix_label": lane["label"], "source_type": "demuxlet_singlet", "n_deposited_filtered_cells": int(counts.shape[1]), "n_marker_gated_cells": n_selected, "n_demuxlet_singlets": int(assignments.eq(donor).sum()), "passes_cell_threshold": n_selected >= MIN_CELLS, "marker_gate": GATE})
                if n_selected >= MIN_CELLS:
                    vectors.append(np.asarray(counts[:, selected_donor].sum(axis=1)).ravel().astype(np.int64))
            source_rows.extend(source_rows_for(paths, gsm=lane["gsm"], donor=";".join(lane["donors"]), group="IPF", site="Chicago"))

    donors = pd.DataFrame(donor_rows)
    donors.to_csv(RUN_DIR / "tables" / "GSE271789_full_marker_gate_cells_per_donor.tsv", sep="\t", index=False)
    if donors.donor.duplicated().any() or len(donors) != 38:
        raise RuntimeError("STOP: donor identities are non-unique or expected 38 donors were not assembled")
    included = donors.loc[donors.passes_cell_threshold].copy().reset_index(drop=True)
    if len(included) != len(vectors):
        raise RuntimeError("STOP: pseudobulk-vector / donor alignment failure")
    group_sizes = included.group.value_counts().to_dict()
    if group_sizes.get("Control", 0) < 3 or group_sizes.get("IPF", 0) < 3:
        raise RuntimeError(f"STOP: insufficient donors after gate: {group_sizes}")
    if set(included.site) != {"Mexico City", "New Haven", "Chicago"} or (included.groupby("site").group.nunique().loc[["Mexico City", "New Haven"]] < 2).any():
        raise RuntimeError("STOP: unexpected site/group structure after marker gate")
    if reference_features is None:
        raise RuntimeError("STOP: no feature table loaded")

    matrix = np.vstack(vectors)
    included["library_size_marker_gated"] = matrix.sum(axis=1)
    coldata_path = RUN_DIR / "tables" / "GSE271789_full_classical_monocyte_pseudobulk_coldata.tsv"
    included.to_csv(coldata_path, sep="\t", index=False)
    count_table = reference_features.copy()
    for index, donor in enumerate(included.donor):
        count_table[donor] = matrix[index]
    counts_path = RUN_DIR / "tables" / "GSE271789_full_classical_monocyte_pseudobulk_counts.tsv.gz"
    count_table.to_csv(counts_path, sep="\t", index=False, compression="gzip")

    adata = ad.AnnData(X=sp.csr_matrix(matrix), obs=included.set_index("donor"), var=reference_features.set_index("gene_id"))
    adata.layers["counts"] = adata.X.copy()
    adata.uns["provenance"] = {"dataset": "GSE271789", "tissue": "PBMC", "unit_of_replication": "donor", "count_state": "Cell Ranger filtered raw integer UMI counts", "marker_gate": GATE, "Chicago_rule": task["parameters"]["approved"]["demuxlet_rule"], "overlap_audit": task["metadata_decisions"]["overlap_audit"]}
    adata.write_h5ad(RUN_DIR / "objects" / "GSE271789_full_classical_monocyte_pseudobulk_raw_counts.h5ad")

    edge_all, edge_target = RUN_DIR / "tables" / "GSE271789_full_edgeR_all_genes.tsv", RUN_DIR / "tables" / "GSE271789_full_edgeR_KCNE1.tsv"
    deseq_all, deseq_target = RUN_DIR / "tables" / "GSE271789_full_DESeq2_all_genes.tsv", RUN_DIR / "tables" / "GSE271789_full_DESeq2_KCNE1.tsv"
    run_r(os.environ["KCNE1_CONTEXT_EDGER_RSCRIPT"], CODE_DIR / "run_edger_models.R", [counts_path, coldata_path, edge_all, edge_target], RUN_DIR / "logs" / "edgeR.log")
    run_r(os.environ["KCNE1_CONTEXT_DESEQ2_RSCRIPT"], CODE_DIR / "run_deseq2_models.R", [counts_path, coldata_path, deseq_all, deseq_target], RUN_DIR / "logs" / "DESeq2.log")
    edge, deseq = pd.read_csv(edge_target, sep="\t"), pd.read_csv(deseq_target, sep="\t")
    if len(edge) != 2 or len(deseq) != 2 or set(edge.model) != {"unadjusted_group", "site_adjusted"} or set(deseq.model) != {"unadjusted_group", "site_adjusted"}:
        raise RuntimeError("STOP: incomplete model output")
    summary = pd.concat([edge.assign(engine="edgeR", ci95_lo=np.nan, ci95_hi=np.nan), deseq.assign(engine="DESeq2")], ignore_index=True)
    summary["dataset"] = "GSE271789_full_PBMC_overlap_unresolved"
    summary["n_control"] = group_sizes["Control"]
    summary["n_ipf"] = group_sizes["IPF"]
    summary["n_donors"] = len(included)
    summary["interpretation_constraint"] = "Potential Yale/New Haven overlap with GSE233844 unresolved; not independent external replication"
    summary = summary[["dataset", "engine", "model", "gene_id", "gene_symbol", "log2FC_IPF_minus_Control", "ci95_lo", "ci95_hi", "p_value", "FDR_genome_wide", "n_control", "n_ipf", "n_donors", "interpretation_constraint"]]
    summary_path = RUN_DIR / "tables" / "KCNE1_GSE271789_full_pbmc_summary.tsv"
    summary.to_csv(summary_path, sep="\t", index=False)

    target_index = np.flatnonzero(reference_features.gene_symbol.to_numpy() == "KCNE1")
    if len(target_index) != 1:
        raise RuntimeError("STOP: KCNE1 absent or non-unique for visualisation")
    donor_expression = included[["gsm", "donor", "group", "site", "source_type"]].copy()
    donor_expression["KCNE1_raw_pseudobulk"] = matrix[:, int(target_index[0])]
    donor_expression["KCNE1_log2CPM"] = np.log2(1e6 * donor_expression.KCNE1_raw_pseudobulk / np.maximum(matrix.sum(axis=1), 1) + 1)
    donor_expression.to_csv(RUN_DIR / "tables" / "GSE271789_full_KCNE1_pseudobulk_by_donor.tsv", sep="\t", index=False)
    fig, ax = plt.subplots(figsize=(8.2, 5.2))
    colors = {"Control": "#7f8990", "IPF": "#c85a5a"}
    sites = ["Mexico City", "New Haven", "Chicago"]
    for x, site in enumerate(sites):
        part = donor_expression.loc[donor_expression.site == site]
        for group in ["Control", "IPF"]:
            values = part.loc[part.group == group, "KCNE1_log2CPM"].to_numpy()
            if len(values):
                ax.scatter(np.linspace(x - .13, x + .13, len(values)), values, color=colors[group], s=48, label=group if x == 0 else None)
    ax.set(xticks=range(len(sites)), xticklabels=sites, ylabel="KCNE1 donor pseudobulk log2(CPM + 1)", title="GSE271789 full PBMC marker-defined classical monocytes")
    ax.legend(frameon=False)
    fig.tight_layout()
    figure_path = RUN_DIR / "figures" / "KCNE1_GSE271789_full_pbmc_by_site.png"
    fig.savefig(figure_path, dpi=220, bbox_inches="tight")

    pd.DataFrame(source_rows).to_csv(RUN_DIR / "manifests" / "source_files_sha256.tsv", sep="\t", index=False)
    (RUN_DIR / "manifests" / "input_manifest.json").write_text(json.dumps({"created_at": datetime.now(timezone.utc).isoformat(), "dataset": "GSE271789", "selected_donors_before_gate": donors[["gsm", "donor", "group", "site", "source_type"]].to_dict(orient="records"), "source_files": source_rows}, indent=2))
    output_paths = [summary_path, coldata_path, counts_path, figure_path, RUN_DIR / "objects" / "GSE271789_full_classical_monocyte_pseudobulk_raw_counts.h5ad", edge_all, edge_target, deseq_all, deseq_target]
    (RUN_DIR / "manifests" / "output_manifest.json").write_text(json.dumps({"schema_version": 1, "status": "complete", "files": [{"path": str(p), "bytes": p.stat().st_size, "sha256": sha256(p)} for p in output_paths]}, indent=2))
    qa = {"checked_at": datetime.now(timezone.utc).isoformat(), "technical_status": "pass", "scientific_acceptance": "pending_human_review", "source_dataset": "GSE271789", "target_gene": "KCNE1", "pre_gate_donors": {"Control": 15, "IPF": 23}, "donors_after_gate": group_sizes, "marker_gate": GATE, "checks": {"official_soft_metadata_verified": True, "Chicago_demuxlet_mapping_verified": True, "matrix_dimensions_verified": True, "feature_order_verified": True, "all_retained_donors_pass_min_cells": bool(included.passes_cell_threshold.all()), "site_adjusted_design_completed": True, "edgeR_and_DESeq2_completed": True}, "limitations": [task["metadata_decisions"]["overlap_audit"], "Chicago contains IPF only, so site-adjusted inference depends on within-site IPF/control contrasts in Mexico City and New Haven.", "Marker-defined monocyte identity is provisional and does not replace author annotation or biological validation."], "outputs": {"summary": str(summary_path), "figure": str(figure_path)}}
    (RUN_DIR / "qa" / "qa_report.json").write_text(json.dumps(qa, indent=2))
    task["status"] = "technical_complete"
    (RUN_DIR / "run_configuration.json").write_text(json.dumps(task, indent=2))
    print(summary.to_string(index=False))
    print(f"QA: {RUN_DIR / 'qa' / 'qa_report.json'}")


if __name__ == "__main__":
    main()
