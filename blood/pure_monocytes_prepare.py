"""Aggregate marker-guided blood monocytes (46,310 singlets; excluding DC and mixed groups) by donor."""
from __future__ import annotations

import csv
import gzip
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from kcne1_paths import REPRO_ROOT, RUN_DIR

PURE_STATES = ("Classical_Monocyte", "Intermediate_Monocyte", "Nonclassical_Monocyte")


def main() -> None:
    base = REPRO_ROOT / "data/processed"
    out_dir = RUN_DIR / "blood/pure_monocytes"
    out_dir.mkdir(parents=True, exist_ok=True)

    mc_rows = list(csv.DictReader((base / "manual_monocyte_states/manual_monocyte_state_coldata.tsv").open(), delimiter="\t"))
    bc_rows = list(csv.DictReader((base / "broad_monocytes_parent/broad_monocytes_coldata.tsv").open(), delimiter="\t"))
    donor_order = [r["patient_id"] for r in bc_rows]
    assert len(donor_order) == 38, f"Expected 38 donors, got {len(donor_order)}"

    sample_to_donor: dict[str, str] = {}
    state_totals: dict[str, int] = defaultdict(int)
    donor_cell_totals: dict[str, int] = defaultdict(int)
    donor_lib_totals: dict[str, int] = defaultdict(int)
    for r in mc_rows:
        st = r["cell_state"]
        assert st in PURE_STATES, f"Unexpected state: {st}"
        sample_to_donor[r["sample"]] = r["patient_id"]
        state_totals[st] += int(r["n_cells"])
        donor_cell_totals[r["patient_id"]] += int(r["n_cells"])
        donor_lib_totals[r["patient_id"]] += int(r["library_size"])

    assert sum(state_totals.values()) == 46310, f"Unexpected pure-monocyte singlet total: {sum(state_totals.values())}"

    det_path = RUN_DIR / "blood/results/parent_only_donor_annotation_detection.tsv"
    exp_kcne1: dict[str, int] | None = None
    if det_path.exists():
        exp_kcne1 = defaultdict(int)
        exp_cells: dict[str, int] = defaultdict(int)
        for r in csv.DictReader(det_path.open(), delimiter="\t"):
            if r["annotation"] in PURE_STATES:
                exp_kcne1[r["patient_id"]] += int(float(r["KCNE1_UMI"]))
                exp_cells[r["patient_id"]] += int(r["n_cells"])
        assert all(donor_cell_totals[d] == exp_cells[d] for d in donor_order), "Donor cell-count mismatch"

    donor_idx = {d: i for i, d in enumerate(donor_order)}
    m_cnt_path = base / "manual_monocyte_states/manual_monocyte_state_raw_counts.tsv.gz"
    out_cnt = out_dir / "pure_monocytes_46310_counts.tsv"
    out_md = out_dir / "pure_monocytes_46310_coldata.tsv"

    kcne1_sums = None
    n_genes_total = 0
    n_genes_ge9 = 0
    with gzip.open(m_cnt_path, "rt") as fin, out_cnt.open("w", newline="") as fout:
        hdr = fin.readline().rstrip("\n").split("\t")
        col_donors = [donor_idx[sample_to_donor[s]] for s in hdr[1:]]
        fout.write("gene\t" + "\t".join(donor_order) + "\n")
        for line in fin:
            parts = line.rstrip("\n").split("\t")
            g = parts[0]
            sums = [0] * len(donor_order)
            for idx_d, v in zip(col_donors, parts[1:]):
                if v != "0":
                    sums[idx_d] += int(v)
            n_genes_total += 1
            if sum(1 for x in sums if x > 0) >= 9:
                n_genes_ge9 += 1
            if g == "KCNE1":
                kcne1_sums = sums
            fout.write(g + "\t" + "\t".join(str(x) for x in sums) + "\n")

    assert kcne1_sums is not None, "KCNE1 missing from count matrix"
    if exp_kcne1 is not None:
        assert kcne1_sums == [exp_kcne1[d] for d in donor_order], "KCNE1 UMI mismatch"

    with out_md.open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["patient_id", "gsm", "disease_group", "disease", "age", "sex", "n_cells", "total_library_UMI", "KCNE1_total_UMI"])
        for i, r in enumerate(bc_rows):
            d = r["patient_id"]
            dis = "Control" if r["disease_group"] == "Control" else "IPF"
            w.writerow([d, r["gsm"], r["disease_group"], dis, r["age"], r["sex"], donor_cell_totals[d], donor_lib_totals[d], kcne1_sums[i]])

    print(f"Prepared {out_cnt.name}: {n_genes_total} genes ({n_genes_ge9} detected in >=9 donors); 46,310 singlets across 38 donors.")


if __name__ == "__main__":
    main()
