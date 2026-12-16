#!/usr/bin/env python3
"""Uniform lead-cis-eQTL Wald screen of adjusted disease DEGs against FinnGen R5."""
from __future__ import annotations

import argparse
import csv
import gzip
import math
from collections import defaultdict
from pathlib import Path


COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}
PALINDROMIC = {frozenset(("A", "T")), frozenset(("C", "G"))}


def bh_adjust(values: list[float]) -> list[float]:
    n = len(values)
    order = sorted(range(n), key=values.__getitem__)
    adjusted = [math.nan] * n
    running = 1.0
    for reverse_rank, index in enumerate(reversed(order), start=1):
        rank = n - reverse_rank + 1
        running = min(running, values[index] * n / rank)
        adjusted[index] = min(1.0, running)
    return adjusted


def harmonise(exp_a: str, exp_b: str, out_ref: str, out_alt: str) -> tuple[str, int | None]:
    alleles = (exp_a, exp_b, out_ref, out_alt)
    if any(a not in COMPLEMENT for a in alleles):
        return "invalid_or_indel_allele", None
    if frozenset((exp_a, exp_b)) in PALINDROMIC:
        return "palindromic_excluded", None
    if exp_a == out_alt and exp_b == out_ref:
        return "direct_assessed_equals_outcome_alt", 1
    if exp_a == out_ref and exp_b == out_alt:
        return "direct_assessed_equals_outcome_ref", -1
    comp_a, comp_b = COMPLEMENT[exp_a], COMPLEMENT[exp_b]
    if comp_a == out_alt and comp_b == out_ref:
        return "strand_flip_assessed_equals_outcome_alt", 1
    if comp_a == out_ref and comp_b == out_alt:
        return "strand_flip_assessed_equals_outcome_ref", -1
    return "allele_mismatch", None


def write_tsv(path: Path, rows: list[dict[str, object]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--candidates", required=True, type=Path)
    parser.add_argument("--counts", required=True, type=Path)
    parser.add_argument("--exposures", required=True, type=Path)
    parser.add_argument("--outcomes", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    args = parser.parse_args()

    with args.candidates.open(newline="") as handle:
        candidates = list(csv.DictReader(handle, delimiter="\t"))
    candidate_by_gene = {r["gene"]: r for r in candidates}
    with args.counts.open(newline="") as handle:
        counts = {r["gene"]: int(r["n_eligible_eqtlgen_cis_eqtls"]) for r in csv.DictReader(handle, delimiter="\t")}

    outcomes_by_snp: dict[str, list[dict[str, str]]] = defaultdict(list)
    with gzip.open(args.outcomes, "rt", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            outcomes_by_snp[row["SNP"]].append(row)

    exposures_by_gene: dict[str, list[dict[str, str]]] = defaultdict(list)
    with gzip.open(args.exposures, "rt", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            exposures_by_gene[row["gene"]].append(row)
    for rows in exposures_by_gene.values():
        rows.sort(key=lambda r: (float(r["pval_exposure"]), r["SNP"]))

    selected: list[dict[str, object]] = []
    all_status: list[dict[str, object]] = []
    for gene in sorted(candidate_by_gene):
        candidate = candidate_by_gene[gene]
        status = dict(candidate)
        status["n_eligible_eqtlgen_cis_eqtls"] = counts.get(gene, 0)
        status["n_eqtls_with_finngen_match"] = 0
        status["n_harmonisable_nonpalindromic"] = 0
        failure_reasons: dict[str, int] = defaultdict(int)
        usable: list[tuple[dict[str, str], dict[str, str], str, int]] = []
        for exp in exposures_by_gene.get(gene, []):
            outcome_rows = outcomes_by_snp.get(exp["SNP"], [])
            if len(outcome_rows) != 1:
                failure_reasons["outcome_missing" if not outcome_rows else "outcome_duplicate_rsid"] += 1
                continue
            status["n_eqtls_with_finngen_match"] += 1
            out = outcome_rows[0]
            harmonisation, sign = harmonise(exp["assessed_allele"], exp["other_allele"], out["ref_outcome"], out["alt_outcome"])
            if sign is None:
                failure_reasons[harmonisation] += 1
                continue
            status["n_harmonisable_nonpalindromic"] += 1
            usable.append((exp, out, harmonisation, sign))

        if not usable:
            if status["n_eligible_eqtlgen_cis_eqtls"] == 0:
                status["screen_status"] = "NOT_TESTED_NO_GENOMEWIDE_SIGNIFICANT_EQTLGEN_CIS_EQTL"
            elif status["n_eqtls_with_finngen_match"] == 0:
                status["screen_status"] = "NOT_TESTED_NO_FINNGEN_R5_MATCH"
            else:
                status["screen_status"] = "NOT_TESTED_NO_HARMONISABLE_NONPALINDROMIC_INSTRUMENT"
            status["non_test_detail"] = ";".join(f"{k}:{v}" for k, v in sorted(failure_reasons.items()))
            all_status.append(status)
            continue

        exp, out, harmonisation, sign = usable[0]
        bx = float(exp["beta_exposure_approx"])
        sex = float(exp["se_exposure_approx"])
        by_alt = float(out["beta_outcome_alt"])
        sey = float(out["se_outcome"])
        by = sign * by_alt
        if not all(math.isfinite(v) for v in (bx, sex, by, sey)) or bx == 0 or sex <= 0 or sey <= 0:
            status["screen_status"] = "NOT_TESTED_NONFINITE_SELECTED_INSTRUMENT"
            status["non_test_detail"] = "selected instrument had invalid beta or SE"
            all_status.append(status)
            continue
        beta = by / bx
        se = abs(sey / bx)
        z = beta / se
        pvalue = math.erfc(abs(z) / math.sqrt(2.0))
        row: dict[str, object] = {
            **candidate,
            "screen_status": "TESTED",
            "non_test_detail": "",
            "n_eligible_eqtlgen_cis_eqtls": status["n_eligible_eqtlgen_cis_eqtls"],
            "n_eqtls_with_finngen_match": status["n_eqtls_with_finngen_match"],
            "n_harmonisable_nonpalindromic": status["n_harmonisable_nonpalindromic"],
            "SNP": exp["SNP"],
            "ensembl_gene": exp["ensembl_gene"],
            "chr": exp["chr"],
            "pos": exp["pos"],
            "effect_allele_exposure": exp["assessed_allele"],
            "other_allele_exposure": exp["other_allele"],
            "beta_exposure_approx": bx,
            "se_exposure_approx": sex,
            "pval_exposure": float(exp["pval_exposure"]),
            "F_statistic": float(exp["F_statistic"]),
            "ref_outcome": out["ref_outcome"],
            "alt_outcome": out["alt_outcome"],
            "beta_outcome_aligned": by,
            "se_outcome": sey,
            "pval_outcome_reported": float(out["pval_outcome_reported"]),
            "harmonisation": harmonisation,
            "wald_beta_per_approx_SD_expression": beta,
            "wald_se": se,
            "wald_OR": math.exp(beta),
            "wald_OR_lci95": math.exp(beta - 1.96 * se),
            "wald_OR_uci95": math.exp(beta + 1.96 * se),
            "wald_pvalue": pvalue,
            "DE_MR_same_sign_descriptive": (float(candidate["de_log2FC_IPF_minus_Control"]) * beta) > 0,
            "effect_scale_note": "eQTLGen Z/sqrt(N) approximation; OR scale is not directly interchangeable with OpenGWAS beta-scaled historical MR",
        }
        selected.append(row)
        all_status.append(row)

    pvalues = [float(r["wald_pvalue"]) for r in selected]
    fdrs = bh_adjust(pvalues)
    for row, fdr in zip(selected, fdrs):
        row["wald_BH_FDR_all_evaluable_genes"] = fdr
    selected.sort(key=lambda r: (float(r["wald_pvalue"]), r["gene"]))
    for rank, row in enumerate(selected, start=1):
        row["wald_nominal_P_rank"] = rank
    rank_by_gene = {r["gene"]: r for r in selected}
    for status in all_status:
        tested = rank_by_gene.get(status["gene"])
        if tested is not None:
            status.update(tested)
        else:
            status["wald_BH_FDR_all_evaluable_genes"] = ""
            status["wald_nominal_P_rank"] = ""

    base_fields = list(candidates[0]) + [
        "screen_status", "non_test_detail", "n_eligible_eqtlgen_cis_eqtls", "n_eqtls_with_finngen_match",
        "n_harmonisable_nonpalindromic", "SNP", "ensembl_gene", "chr", "pos", "effect_allele_exposure",
        "other_allele_exposure", "beta_exposure_approx", "se_exposure_approx", "pval_exposure", "F_statistic",
        "ref_outcome", "alt_outcome", "beta_outcome_aligned", "se_outcome", "pval_outcome_reported",
        "harmonisation", "wald_beta_per_approx_SD_expression", "wald_se", "wald_OR", "wald_OR_lci95",
        "wald_OR_uci95", "wald_pvalue", "wald_BH_FDR_all_evaluable_genes", "wald_nominal_P_rank",
        "DE_MR_same_sign_descriptive", "effect_scale_note",
    ]
    write_tsv(args.outdir / "04_selected_primary_instruments_and_MR.tsv", selected, base_fields)
    write_tsv(args.outdir / "05_ranked_primary_MR.tsv", selected, base_fields)
    write_tsv(args.outdir / "05_nominal_P_lt_0.05_shortlist.tsv", [r for r in selected if float(r["wald_pvalue"]) < 0.05], base_fields)
    write_tsv(args.outdir / "05_all_candidate_status.tsv", sorted(all_status, key=lambda r: (r["screen_status"] != "TESTED", r["gene"])), base_fields)
    write_tsv(args.outdir / "05_KCNE1_status.tsv", [r for r in all_status if r["gene"] == "KCNE1"], base_fields)
    print(f"candidate_genes={len(candidates)} evaluable={len(selected)} nominal_p_lt_0.05={sum(float(r['wald_pvalue'])<0.05 for r in selected)} BH_FDR_lt_0.05={sum(float(r['wald_BH_FDR_all_evaluable_genes'])<0.05 for r in selected)}")


if __name__ == "__main__":
    main()
