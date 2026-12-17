"""Descriptive donor-pseudobulk detection, UMI and CPM summaries for KCNE1 and potassium-channel partners."""
from __future__ import annotations

import csv
import gzip
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from kcne1_paths import PROJECT_ROOT, REPRO_ROOT, RUN_DIR

TARGETS = ("KCNE1", "KCNQ1", "KCNH2", "KCNN4", "KCNK6")
LUNG_STATES = ("cMonocyte", "ncMonocyte", "Macrophage", "Macrophage_Alveolar")


def main() -> None:
    ana_dir = RUN_DIR / "blood/pure_monocytes"
    ana_dir.mkdir(parents=True, exist_ok=True)

    gid_path = PROJECT_ROOT / "data_GEO/GSE136831/GSE136831_AllCells.GeneIDs.txt.gz"
    ens_to_sym: dict[str, str] = {}
    with gzip.open(gid_path, "rt") as fh:
        fh.readline()
        for line in fh:
            p = [x.strip().strip('"') for x in line.strip().split("\t")]
            if len(p) >= 2 and p[1] in TARGETS:
                ens_to_sym[p[0]] = p[1]

    lmd = list(csv.DictReader((REPRO_ROOT / "data/processed/lung/tables/GSE136831_myeloid_pseudobulk_coldata.tsv").open(), delimiter="\t"))
    lib_info = {r["sample"]: (r["cell_type"], r["disease"], int(r["n_cells"])) for r in lmd}
    lp = REPRO_ROOT / "data/processed/lung/objects/GSE136831_myeloid_subject_subtype_raw_counts.csv.gz"
    lung_rows: dict[str, np.ndarray] = {}
    with gzip.open(lp, "rt") as fh:
        rdr = csv.reader(fh)
        hdr = next(rdr)
        # The deposited pseudobulk has gene_id and gene_symbol before samples.
        offset = 2 if len(hdr) > 1 and hdr[1] == "gene_symbol" else 1
        valid_cols = [
            (i, lib_info[c][0], lib_info[c][1], lib_info[c][2])
            for i, c in enumerate(hdr[offset:])
            if c in lib_info and lib_info[c][1] in ("Control", "IPF")
        ]
        lib_totals = np.zeros(len(hdr) - offset, dtype=np.int64)
        for row in rdr:
            g = row[0]
            vals = np.array([int(x) for x in row[offset:]], dtype=np.int64)
            lib_totals += vals
            if g in ens_to_sym:
                lung_rows[ens_to_sym[g]] = vals

    out_rows = []
    for g in TARGETS:
        vals = lung_rows[g]
        for ct in LUNG_STATES:
            c_idx = [i for i, t, d, _ in valid_cols if t == ct and d == "Control"]
            i_idx = [i for i, t, d, _ in valid_cols if t == ct and d == "IPF"]
            cv, iv = vals[c_idx], vals[i_idx]
            ccpm = cv / lib_totals[c_idx] * 1e6
            icpm = iv / lib_totals[i_idx] * 1e6
            out_rows.append([
                "GSE136831_lung", ct, g,
                len(cv), int((cv > 0).sum()), int(cv.sum()), float(np.median(cv)), float(np.median(ccpm)),
                len(iv), int((iv > 0).sum()), int(iv.sum()), float(np.median(iv)), float(np.median(icpm)),
            ])

    pm_md = list(csv.DictReader((ana_dir / "pure_monocytes_46310_coldata.tsv").open(), delimiter="\t"))
    c_b = [i for i, r in enumerate(pm_md) if r["disease"] == "Control"]
    i_b = [i for i, r in enumerate(pm_md) if r["disease"] == "IPF"]
    b_tots = np.array([int(r["total_library_UMI"]) for r in pm_md], dtype=np.float64)
    with (ana_dir / "pure_monocytes_46310_counts.tsv").open() as fh:
        fh.readline()
        for line in fh:
            g = line.split("\t", 1)[0]
            if g in TARGETS:
                vals = np.array([int(x) for x in line.rstrip("\n").split("\t")[1:]], dtype=np.int64)
                cv, iv = vals[c_b], vals[i_b]
                ccpm = cv / b_tots[c_b] * 1e6
                icpm = iv / b_tots[i_b] * 1e6
                out_rows.append([
                    "GSE233844_blood", "Pure_monocytes_46310", g,
                    len(cv), int((cv > 0).sum()), int(cv.sum()), float(np.median(cv)), float(np.median(ccpm)),
                    len(iv), int((iv > 0).sum()), int(iv.sum()), float(np.median(iv)), float(np.median(icpm)),
                ])

    out_path = ana_dir / "k_channel_partner_pseudobulk_summary.tsv"
    with out_path.open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow([
            "dataset", "population", "gene",
            "n_ctrl", "ctrl_pos_donors", "ctrl_total_UMI", "ctrl_median_UMI", "ctrl_median_CPM",
            "n_ipf", "ipf_pos_donors", "ipf_total_UMI", "ipf_median_UMI", "ipf_median_CPM",
        ])
        w.writerows(out_rows)
    print(f"Wrote {out_path.name}: {len(out_rows)} descriptive rows.")


if __name__ == "__main__":
    main()
