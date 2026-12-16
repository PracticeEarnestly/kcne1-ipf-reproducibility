#!/usr/bin/env python3
"""Build the reader-oriented S1-S5 workbook from accepted results.

This script changes presentation only. It does not fit a model or recalculate a
scientific result. Exact machine-readable inputs remain under reproducibility/.
"""
from __future__ import annotations

import argparse
import re
from pathlib import Path

import openpyxl
import pandas as pd
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

HEADER = "DCE6F1"
SECTION = "EEF3F7"


def read_records(workbook: openpyxl.Workbook, sheet: str, first_column: str) -> pd.DataFrame:
    rows = list(workbook[sheet].values)
    header_i = next(i for i, row in enumerate(rows) if row and row[0] == first_column)
    keys = list(rows[header_i])
    return pd.DataFrame([dict(zip(keys, row)) for row in rows[header_i + 1:] if any(v is not None for v in row)])


def style_sheet(ws, header_rows: list[int], freeze_row: int, *, landscape: bool = False) -> None:
    ws.sheet_view.showGridLines = False
    ws.freeze_panes = f"A{freeze_row}"
    for row in ws.iter_rows():
        for cell in row:
            cell.alignment = Alignment(wrap_text=cell.row <= 5, vertical="top")
    for row_i in header_rows:
        for cell in ws[row_i]:
            if cell.value is not None:
                cell.font = Font(bold=True)
                cell.fill = PatternFill("solid", fgColor=HEADER)
                cell.alignment = Alignment(wrap_text=True, vertical="top")
    for j in range(1, ws.max_column + 1):
        sample = [str(ws.cell(i, j).value) for i in range(1, min(ws.max_row, 204) + 1) if ws.cell(i, j).value is not None]
        ws.column_dimensions[get_column_letter(j)].width = min(34, max([10] + [len(v) + 2 for v in sample]))
    if landscape or ws.max_column >= 8:
        ws.page_setup.orientation = "landscape"
    ws.page_setup.fitToWidth = 1
    ws.page_setup.fitToHeight = 0
    ws.sheet_properties.pageSetUpPr.fitToPage = True


def add_title(ws, title: str, note: str) -> None:
    ws.cell(1, 1, title).font = Font(bold=True, size=12)
    ws.cell(2, 1, note)
    ws.cell(2, 1).alignment = Alignment(wrap_text=True, vertical="top")


def add_section(ws, row: int, label: str) -> None:
    ws.cell(row, 1, label).font = Font(bold=True)
    ws.cell(row, 1).fill = PatternFill("solid", fgColor=SECTION)


def write_frame(ws, header_row: int, frame: pd.DataFrame, *, na_label: str | None = None) -> int:
    for j, column in enumerate(frame.columns, 1):
        ws.cell(header_row, j, column)
    for i, row in enumerate(frame.itertuples(index=False, name=None), header_row + 1):
        for j, value in enumerate(row, 1):
            if pd.isna(value):
                value = na_label
            ws.cell(i, j, value)
    return header_row + len(frame)


def apply_formats(ws, header_row: int, last_row: int, formats: dict[str, str]) -> None:
    headers = {cell.value: cell.column for cell in ws[header_row] if cell.value is not None}
    for name, number_format in formats.items():
        if name not in headers:
            continue
        for row in range(header_row + 1, last_row + 1):
            if isinstance(ws.cell(row, headers[name]).value, (int, float)):
                ws.cell(row, headers[name]).number_format = number_format


def ci_text(low, high) -> str:
    if pd.isna(low) or pd.isna(high):
        return "NA"
    return f"{float(low):.3f} to {float(high):.3f}"


def p_note(value):
    return "Not calculated" if pd.isna(value) else value


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--baseline-workbook", required=True, type=Path)
    parser.add_argument("--analysis-run", required=True, type=Path)
    parser.add_argument("--revision-run", required=True, type=Path)
    parser.add_argument("--top5-mixed", required=True, type=Path)
    parser.add_argument("--dice", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()

    baseline = openpyxl.load_workbook(args.baseline_workbook, data_only=False)
    wb = openpyxl.Workbook()
    wb.remove(wb.active)

    s1_source = read_records(baseline, "S1_Datasets", "Resource").iloc[:9].copy()
    s1_source["Total IPF n"] = [None, 25, 32, 4, 6, 75, 60, 93, 57]
    retained_resources = ["DICE", "GSE233844", "GSE136831", "GSE249513", "GSE264196", "GSE38958", "GSE33566", "GSE93606"]
    s1_source = s1_source.loc[s1_source["Resource"].isin(retained_resources)].copy()
    s1 = s1_source[["Resource", "Use", "Control / healthy n", "Total IPF n", "Eligibility / interpretation"]].copy()
    s1.columns = ["Resource", "Role", "Control/healthy, n", "IPF, n", "Eligibility or interpretation"]
    s1["Control/healthy, n"] = s1.apply(
        lambda row: {"GSE38958": 35, "GSE33566": 28, "GSE93606": 20}.get(
            row["Resource"], row["Control/healthy, n"]
        ),
        axis=1,
    )
    s1["Role"] = s1.apply(
        lambda row: {
            "GSE38958": "PBMC five-candidate expression",
            "GSE33566": "Whole-blood five-candidate expression",
            "GSE93606": "Whole-blood five-candidate expression",
        }.get(row["Resource"], row["Role"]),
        axis=1,
    )
    material = {
        "DICE": "Healthy immune-cell reference",
        "GSE233844": "PBMC",
        "GSE136831": "Lung tissue",
        "GSE249513": "PBMC",
        "GSE264196": "PBMC",
        "GSE38958": "PBMC",
        "GSE33566": "Peripheral whole blood (PAXgene)",
        "GSE93606": "Peripheral whole blood (PAXgene)",
    }
    platform = {
        "DICE": "RNA-seq reference",
        "GSE233844": "10x Genomics 5′ scRNA-seq",
        "GSE136831": "10x Genomics scRNA-seq",
        "GSE249513": "Single-cell RNA-seq",
        "GSE264196": "Single-cell RNA-seq",
        "GSE38958": "Affymetrix GPL5175",
        "GSE33566": "Agilent GPL6480",
        "GSE93606": "Affymetrix GPL11532",
    }
    s1.insert(2, "Material", s1["Resource"].map(material))
    s1.insert(3, "Platform", s1["Resource"].map(platform))
    s1["Eligibility or interpretation"] = s1.apply(
        lambda row: {
            "GSE38958": "GEO deposited 45 controls and 70 IPF samples; 10 controls and 10 IPF samples lacked age, leaving 35/60 age- and sex-complete samples",
            "GSE33566": "GEO deposited 30 controls and 93 IPF samples; two controls lacked age, leaving 28/93 age- and sex-complete samples",
            "GSE93606": "GEO deposited 20 control and 154 IPF profiles; this analysis used 20 control and 57 available baseline IPF profiles and excluded 97 longitudinal IPF follow-up profiles",
        }.get(row["Resource"], row["Eligibility or interpretation"]),
        axis=1,
    )
    s1.loc[s1.Resource.eq("GSE233844"), "Eligibility or interpretation"] = "Discovery cohort; 13 stable and 12 progressive IPF donors; age and sex complete"
    s1.loc[s1.Resource.eq("GSE136831"), "Eligibility or interpretation"] = "COPD excluded; ≥10 cells per donor and state"
    ws = wb.create_sheet("S1_Datasets")
    add_title(ws, "Supplementary Table S1. Datasets, analyzed samples, and discovery-cohort characteristics", "n denotes analyzed donor or sample units; DICE n denotes healthy donors. Bulk blood-expression counts are complete cases for age- and sex-adjusted models.")
    add_section(ws, 4, "Datasets")
    end = write_frame(ws, 5, s1, na_label="Not applicable")
    add_section(ws, end + 2, "Discovery-cohort baseline characteristics")
    ws.cell(end + 3, 1, "Age and sex were available for all 38 discovery donors.")
    demographics = pd.DataFrame([
        ["Donors, n", 13, 13, 12],
        ["Age, years, mean (SD)", "71.0 (4.2)", "69.9 (6.1)", "70.8 (7.0)"],
        ["Age, years, median (Q1–Q3)", "70.0 (68.0–72.0)", "70.0 (66.0–73.0)", "71.5 (66.2–75.2)"],
        ["Female, n (%)", "3 (23.1)", "3 (23.1)", "2 (16.7)"],
    ], columns=["Characteristic", "Control", "Stable IPF", "Progressive IPF"])
    demo_header = end + 4
    write_frame(ws, demo_header, demographics)
    style_sheet(ws, [5, demo_header], 6)
    ws.column_dimensions["B"].width = 32
    ws.column_dimensions["C"].width = 32
    ws.column_dimensions["D"].width = 28
    ws.column_dimensions["G"].width = 48

    analysis = args.analysis_run
    complete = pd.read_csv(analysis / "results/genetics/all_global_DEG_candidate_status.tsv", sep="\t")
    ranked = pd.read_csv(analysis / "results/genetics/05_ranked_primary_MR.tsv", sep="\t")
    discovery = pd.read_csv(analysis / "results/discovery/all_PBMC_DESeq2_summary.tsv", sep="\t").set_index("metric").value
    build = pd.read_csv(analysis / "results/discovery/all_PBMC_build_summary.tsv", sep="\t").set_index("metric").value
    eqtl_counts = pd.read_csv(analysis / "results/genetics/eligible_eqtl_counts.tsv", sep="\t")

    flow = pd.DataFrame([
        ["All retained PBMC singlets", int(build.cells_after_doublet_filter), "All PBMC types after sample-wise doublet filtering; no cell-type preselection"],
        ["Donor pseudobulk libraries", int(build.donors), "13 controls and 25 IPF donors"],
        ["Genes tested", int(discovery.genes_tested), "Nonzero counts in at least 9 of 38 donors"],
        ["All-PBMC IPF–control DEGs", int(discovery.primary_DEGs_BH05), "Genome-wide BH-FDR <0.05"],
        ["Genes with eligible eQTLGen cis-eQTLs", int((eqtl_counts.n_eligible_eqtlgen_cis_eqtls > 0).sum()), "P<5×10⁻⁸ and Z²≥10"],
        ["FinnGen R5-evaluable genes", len(ranked), "One harmonizable non-palindromic lead cis-eQTL"],
        ["Nominal FinnGen R5 P<0.05", int((ranked.wald_pvalue < 0.05).sum()), "Exploratory ranking"],
    ], columns=["Stage", "Value", "Rule or interpretation"])
    top5 = ranked.head(5)[["gene", "de_log2FC_IPF_minus_Control", "de_genomewide_BH_FDR", "SNP", "wald_OR", "wald_OR_lci95", "wald_OR_uci95", "wald_pvalue", "wald_BH_FDR_all_evaluable_genes", "wald_nominal_P_rank"]].copy()
    top5.columns = ["Gene", "All-PBMC log₂FC", "All-PBMC BH-FDR", "Lead cis-eQTL", "R5 Wald OR", "OR 95% CI lower", "OR 95% CI upper", "R5 Wald P", "Screen-wide BH-FDR", "Nominal P rank"]
    ws = wb.create_sheet("S2a_Flow_top5")
    add_title(ws, "Supplementary Table S2a. Candidate-screen flow and leading nominal FinnGen R5 results", "Genes were ranked by nominal FinnGen R5 Wald P; multiplicity-adjusted results for every candidate are retained in Table S2b.")
    end_flow = write_frame(ws, 4, flow)
    add_section(ws, end_flow + 2, "Five-gene follow-up set")
    top_header = end_flow + 3
    top_end = write_frame(ws, top_header, top5)
    apply_formats(ws, 4, end_flow, {"Value": "#,##0"})
    apply_formats(ws, top_header, top_end, {"All-PBMC log₂FC": "0.000", "All-PBMC BH-FDR": "0.00E+00", "R5 Wald OR": "0.000", "OR 95% CI lower": "0.000", "OR 95% CI upper": "0.000", "R5 Wald P": "0.00E+00", "Screen-wide BH-FDR": "0.00E+00", "Nominal P rank": "0"})
    style_sheet(ws, [4, top_header], 5, landscape=True)

    columns = ["gene", "de_log2FC_IPF_minus_Control", "de_pvalue", "de_genomewide_BH_FDR", "screen_status", "non_test_detail", "n_eligible_eqtlgen_cis_eqtls", "SNP", "F_statistic", "harmonisation", "wald_OR", "wald_OR_lci95", "wald_OR_uci95", "wald_pvalue", "wald_BH_FDR_all_evaluable_genes", "wald_nominal_P_rank"]
    s2b = complete.reindex(columns=columns).copy()
    status_map = {
        "TESTED": "Evaluated",
        "NOT_TESTED_NO_FINNGEN_R5_MATCH": "Not evaluated: no FinnGen R5 match",
        "NOT_TESTED_NO_GENOMEWIDE_SIGNIFICANT_EQTLGEN_CIS_EQTL": "Not evaluated: no genome-wide significant eQTLGen cis-eQTL",
        "NOT_TESTED_NO_HARMONISABLE_NONPALINDROMIC_INSTRUMENT": "Not evaluated: no harmonizable non-palindromic instrument",
    }
    s2b["_order"] = s2b.screen_status.ne("TESTED").astype(int)
    s2b = s2b.sort_values(["_order", "wald_nominal_P_rank", "screen_status", "gene"], na_position="last").drop(columns="_order")
    s2b["screen_status"] = s2b.screen_status.map(status_map)
    s2b["non_test_detail"] = s2b.non_test_detail.apply(lambda x: re.sub(r"outcome_missing:(\d+)", r"FinnGen outcome missing for \1 eligible variant(s)", str(x)).replace("palindromic_excluded:", "palindromic variant(s) excluded: ") if pd.notna(x) else "NA")
    s2b["harmonisation"] = s2b.harmonisation.map({
        "direct_assessed_equals_outcome_alt": "Direct; assessed allele = FinnGen alternate allele",
        "direct_assessed_equals_outcome_ref": "Direct; assessed allele = FinnGen reference allele",
        "strand_flip_assessed_equals_outcome_ref": "Strand-flipped; assessed allele = FinnGen reference allele",
    })
    s2b.columns = ["Gene", "All-PBMC log₂FC", "All-PBMC P", "All-PBMC BH-FDR", "R5 evaluation status", "Reason not evaluated", "Eligible cis-eQTLs, n", "Lead cis-eQTL", "Instrument F statistic", "Allele harmonization", "Wald OR", "OR 95% CI lower", "OR 95% CI upper", "Wald P", "Screen-wide BH-FDR", "Nominal P rank"]
    ws = wb.create_sheet("S2b_Complete_R5")
    add_title(ws, f"Supplementary Table S2b. Complete FinnGen R5 results for {len(s2b):,} all-PBMC IPF–control DEGs", "All candidates and non-evaluable outcomes are retained. NA denotes not applicable or unavailable because the gene was not evaluable.")
    end = write_frame(ws, 4, s2b, na_label="NA")
    ws.auto_filter.ref = f"A4:P{end}"
    apply_formats(ws, 4, end, {"All-PBMC log₂FC": "0.000", "All-PBMC P": "0.00E+00", "All-PBMC BH-FDR": "0.00E+00", "Eligible cis-eQTLs, n": "0", "Instrument F statistic": "0.0", "Wald OR": "0.000", "OR 95% CI lower": "0.000", "OR 95% CI upper": "0.000", "Wald P": "0.00E+00", "Screen-wide BH-FDR": "0.00E+00", "Nominal P rank": "0"})
    style_sheet(ws, [4], 5, landscape=True)

    mixed = pd.read_csv(args.top5_mixed, sep="\t")
    status_map = {"EVALUABLE_TARGETED": "Evaluated; targeted analysis", "EVALUABLE_GENOMEWIDE": "Evaluated; genome-wide analysis", "NOT_EVALUABLE_AMBIGUOUS_PLATFORM_MAPPING": "Not evaluable: ambiguous platform mapping"}
    s2c = pd.DataFrame({
        "Cohort": mixed.dataset, "Sample type": mixed.compartment, "Gene": mixed.gene,
        "Control, n": mixed.n_control, "IPF, n": mixed.n_IPF,
        "Adjusted log₂ difference": mixed.log2FC,
        "95% CI": [ci_text(lo, hi) for lo, hi in zip(mixed.CI_low, mixed.CI_high)],
        "P": mixed.P,
        "Genome-wide BH-FDR": ["NA" if str(st).startswith("NOT_EVALUABLE") else p_note(v) for st, v in zip(mixed.status, mixed.BH_FDR_genomewide)],
        "Evaluation status": mixed.status.map(status_map),
    })
    ws = wb.create_sheet("S2c_Bulk_blood")
    add_title(ws, "Supplementary Table S2c. Candidate expression in external PBMC and whole-blood cohorts", "Effects are age- and sex-adjusted IPF–control differences in normalized log₂ expression. No cross-platform pooling was performed. BH-FDR was available only for the genome-wide GSE33566 analysis.")
    end = write_frame(ws, 4, s2c, na_label="NA")
    ws.auto_filter.ref = f"A4:J{end}"
    apply_formats(ws, 4, end, {"Control, n": "0", "IPF, n": "0", "Adjusted log₂ difference": "0.000", "P": "0.00E+00", "Genome-wide BH-FDR": "0.00E+00"})
    style_sheet(ws, [4], 5, landscape=True)
    ws.column_dimensions["J"].width = 42

    dice = pd.read_csv(args.dice).set_index("gene")
    ids = {"TOLLIP": "ENSG00000078902", "RPUSD2": "ENSG00000166133", "ZNF672": "ENSG00000171161", "KCNE1": "ENSG00000180509", "TOMM40L": "ENSG00000158882"}
    mono_cols = [c for c in dice.columns if c.startswith("Monocyte")]
    other_cols = [c for c in dice.columns if c not in mono_cols]
    dice_rows = []
    for gene, ensembl in ids.items():
        row = dice.loc[ensembl].astype(float)
        dice_rows.append({"Gene": gene, "Ensembl ID": ensembl, "Mean TPM: monocyte profiles": row[mono_cols].mean(), "Mean TPM: other profiles": row[other_cols].mean(), "Classical-monocyte TPM": row["Monocyte, classical"], "Nonclassical-monocyte TPM": row["Monocyte, non-classical"], "Highest-expression profile": row.idxmax(), "Highest-profile TPM": row.max()})
    ws = wb.create_sheet("S2d_DICE")
    add_title(ws, "Supplementary Table S2d. DICE reference expression of the five candidate genes", "DICE is a healthy immune-cell reference; these values are not IPF disease comparisons.")
    end = write_frame(ws, 4, pd.DataFrame(dice_rows))
    apply_formats(ws, 4, end, {name: "0.00" for name in ["Mean TPM: monocyte profiles", "Mean TPM: other profiles", "Classical-monocyte TPM", "Nonclassical-monocyte TPM", "Highest-profile TPM"]})
    style_sheet(ws, [4], 5, landscape=True)

    blood = read_records(baseline, "S3_Blood_KCNE1", "Cohort")
    subgroup = blood.loc[blood["Comparison"].astype(str).str.contains("Stable|Progressive", regex=True)].copy()
    source_dir = args.revision_run / "data/processed/table_sources"
    source_dir.mkdir(parents=True, exist_ok=True)
    subgroup.to_csv(source_dir / "S3_outcome_subgroup_results.tsv", sep="\t", index=False)
    blood = blood.loc[~blood["Comparison"].astype(str).str.contains("Stable|Progressive", regex=True)].copy()
    blood["Annotation"] = blood.Annotation.replace({"Broad monocyte parent (original classical + nonclassical)": "Broad monocyte parent", "Classical monocytes (original broad)": "Original broad-class classical monocytes", "Nonclassical monocytes (original broad)": "Original broad-class nonclassical monocytes", "Classical monocytes (marker-guided)": "Marker-guided classical monocytes", "Provisional marker gate": "Provisional monocyte gate"})
    blood["95% CI"] = [ci_text(lo, hi) for lo, hi in zip(blood["CI lower"], blood["CI upper"])]
    blood = blood[["Cohort", "Annotation", "Model role", "Control n", "IPF n", "log₂FC", "95% CI", "P", "Genome-wide BH-FDR"]]
    blood.columns = ["Cohort", "Annotation", "Model", "Control, n", "IPF, n", "log₂FC", "95% CI", "P", "Genome-wide BH-FDR"]
    # Rebuild every discovery-cohort row from the doublet-filtered model outputs.
    result_root = analysis / "results"
    parent = pd.read_csv(result_root / "broad_monocytes/KCNE1_broad_monocytes_models.tsv", sep="\t")
    broad_adjusted = pd.read_csv(args.revision_run / "data/processed/round6_pbmc_deseq2_adjusted_KCNE1.tsv", sep="\t")
    broad_unadjusted = pd.read_csv(args.revision_run / "data/processed/round6_pbmc_deseq2_unadjusted_KCNE1.tsv", sep="\t")
    state = pd.read_csv(result_root / "monocyte_states/manual_monocyte_state_two_model_summary.tsv", sep="\t")
    subgroup_rows = []
    for frame, model_label in [(broad_adjusted, "Age/sex-adjusted primary"), (broad_unadjusted, "Disease-only sensitivity")]:
        for row in frame.loc[frame.contrast.isin(["ControlvsStable", "ControlvsProg"])].itertuples(index=False):
            subgroup_rows.append({
                "Cohort": "GSE233844",
                "Annotation": "Original broad-class classical monocytes" if row.celltype == "classical" else "Original broad-class nonclassical monocytes",
                "Comparison": "Stable IPF vs control" if row.contrast == "ControlvsStable" else "Progressive IPF vs control",
                "Model": model_label,
                "Control n": row.n_control,
                "IPF n": row.n_IPF,
                "log2FC": row.log2FC,
                "CI lower": row.CI_low,
                "CI upper": row.CI_high,
                "P": row.pval,
                "Genome-wide BH-FDR": row.FDR,
            })
    pd.DataFrame(subgroup_rows).to_csv(source_dir / "S3_outcome_subgroup_results.tsv", sep="\t", index=False)
    discovery_rows = []
    for row in parent.itertuples(index=False):
        discovery_rows.append(["GSE233844", "Broad monocyte parent", "Age/sex-adjusted primary" if row.model == "adjusted" else "Disease-only sensitivity", row.n_Control, row.n_IPF, row.log2FC, ci_text(row.CI_low, row.CI_high), row.pval, row.FDR])
    for frame, model_label in [(broad_adjusted, "Age/sex-adjusted primary"), (broad_unadjusted, "Disease-only sensitivity")]:
        for row in frame.loc[frame.contrast.eq("ControlvsAllIPF")].itertuples(index=False):
            label = "Original broad-class classical monocytes" if row.celltype == "classical" else "Original broad-class nonclassical monocytes"
            discovery_rows.append(["GSE233844", label, model_label, row.n_control, row.n_IPF, row.log2FC, ci_text(row.CI_low, row.CI_high), row.pval, row.FDR])
    state_labels = {
        "Classical_Monocyte": "Marker-guided classical monocytes",
        "Intermediate_Monocyte": "Marker-guided intermediate monocytes",
        "Nonclassical_Monocyte": "Marker-guided nonclassical monocytes",
    }
    for row in state.itertuples(index=False):
        discovery_rows.append(["GSE233844", state_labels[row.cell_state], "Age/sex-adjusted primary" if row.model == "age_sex_adjusted" else "Disease-only sensitivity", row.n_control, row.n_IPF, row.log2FC, ci_text(row.CI_low, row.CI_high), row.P, row.FDR])
    discovery_blood = pd.DataFrame(discovery_rows, columns=["Cohort", "Annotation", "Model", "Control, n", "IPF, n", "log₂FC", "95% CI", "P", "Genome-wide BH-FDR"])
    annotation_order = ["Broad monocyte parent", "Original broad-class classical monocytes", "Original broad-class nonclassical monocytes", "Marker-guided classical monocytes", "Marker-guided intermediate monocytes", "Marker-guided nonclassical monocytes"]
    discovery_blood["_annotation_order"] = pd.Categorical(discovery_blood.Annotation, categories=annotation_order, ordered=True)
    discovery_blood["_model_order"] = discovery_blood.Model.map({"Age/sex-adjusted primary": 0, "Disease-only sensitivity": 1})
    discovery_blood = discovery_blood.sort_values(["_annotation_order", "_model_order"]).drop(columns=["_annotation_order", "_model_order"])
    external_blood = blood.loc[~blood.Cohort.eq("GSE233844")].copy()
    external_blood["Model"] = "Exploratory disease-only"
    ws = wb.create_sheet("S3_Blood_KCNE1")
    add_title(ws, "Supplementary Table S3. KCNE1 expression in discovery and external PBMC monocyte populations", "Primary discovery models adjust for age and sex; disease-only models are sensitivity analyses. External PBMC estimates are exploratory, not validation. CIs are nominal 95% Wald intervals.")
    add_section(ws, 4, "Discovery cohort")
    end1 = write_frame(ws, 5, discovery_blood)
    add_section(ws, end1 + 2, "External PBMC cohorts")
    header2 = end1 + 3
    end2 = write_frame(ws, header2, external_blood)
    for h, e in [(5, end1), (header2, end2)]:
        apply_formats(ws, h, e, {"Control, n": "0", "IPF, n": "0", "log₂FC": "0.000", "P": "0.00E+00", "Genome-wide BH-FDR": "0.00E+00"})
    style_sheet(ws, [5, header2], 6, landscape=True)
    ws.column_dimensions["B"].width = 42

    source_s4 = baseline["S4_Annotation"]
    labels = {"Classical_Monocyte": "Classical monocytes", "Intermediate_Monocyte": "Intermediate monocytes", "Nonclassical_Monocyte": "Nonclassical monocytes", "DC": "Dendritic cells", "Monocyte_platelet_mixed": "Monocyte–platelet mixed", "Monocyte_T_NK_mixed": "Monocyte–T/NK mixed", "Monocyte_B_mixed": "Monocyte–B mixed"}
    annotation = pd.read_parquet(args.revision_run / "data/processed/R6_annotation_expression_display.parquet")
    order = ["Classical_Monocyte", "Intermediate_Monocyte", "Nonclassical_Monocyte", "DC", "Monocyte_platelet_mixed", "Monocyte_T_NK_mixed", "Monocyte_B_mixed"]
    categories = []
    for key in order:
        subset = annotation.loc[annotation.manual_celltype_v2.eq(key), "KCNE1_log1p"]
        categories.append([labels.get(key, key.replace("_", " ")), len(subset), float(subset.mean()), int(subset.gt(0).sum()), float(subset.gt(0).mean() * 100)])
    categories = pd.DataFrame(categories, columns=["Cell category", "Cells, n", "Mean KCNE1 log1p expression", "KCNE1-detected cells, n", "Detected cells, %"])
    cross = pd.crosstab(annotation.cell_type, annotation.manual_celltype_v2).reindex(index=["Classical_Monocyte", "NonClassical_Monocyte"], columns=order, fill_value=0)
    cross_headers = ["Original broad category"] + [labels.get(v, v.replace("_", " ")) for v in order]
    crosswalk = cross.reset_index()
    crosswalk.columns = cross_headers
    ws = wb.create_sheet("S4_Annotation")
    add_title(ws, "Supplementary Table S4. Marker-guided cell annotations and KCNE1 detection", "All 55,874 singlet cells in the broad-monocyte parent compartment are retained. Mean expression includes zeros; detection denotes log1p expression >0.")
    add_section(ws, 4, "Current cell categories")
    end1 = write_frame(ws, 5, categories)
    add_section(ws, end1 + 2, "Original broad-to-marker-guided crosswalk")
    ws.cell(end1 + 3, 1, "The original broad and marker-guided categories are not interchangeable; marker evidence is shown in Figure S2.")
    header2 = end1 + 4
    end2 = write_frame(ws, header2, crosswalk)
    apply_formats(ws, 5, end1, {"Cells, n": "#,##0", "Mean KCNE1 log1p expression": "0.000", "KCNE1-detected cells, n": "#,##0", "Detected cells, %": "0.0"})
    for name in cross_headers[1:]:
        apply_formats(ws, header2, end2, {name: "#,##0"})
    style_sheet(ws, [5, header2], 6, landscape=True)
    s4_rows = list(source_s4.values)
    marker_header = next(i for i, row in enumerate(s4_rows) if row[:2] == ("Cell category", "Marker"))
    marker_columns = list(s4_rows[marker_header][:4])
    pd.DataFrame([row[:4] for row in s4_rows[marker_header + 1:] if row[0] is not None], columns=marker_columns).to_csv(source_dir / "annotation_marker_grid_27x7.tsv", sep="\t", index=False)

    src = baseline["S5_Lung"]
    population_map = {"Macrophages": 'Other macrophages (atlas "Macrophage" class)'}
    within = pd.DataFrame([[population_map.get(row[0], row[0]), row[1], row[2], row[3], ci_text(row[4], row[5]), row[6], row[7], row[8]] for row in src.iter_rows(min_row=6, max_row=9, values_only=True)], columns=["Cell population", "Control, n", "IPF, n", "log₂FC", "95% CI", "P", "Genome-wide BH-FDR", "Four-state BH-FDR"])
    omnibus_names = {"lme4_glmer_nb": "Negative-binomial likelihood-ratio test", "limma_voom_duplicateCorrelation": "Voom moderated omnibus test"}
    omnibus = pd.DataFrame([[omnibus_names.get(row[0], row[0]), row[1], row[2] if row[2] is not None else "NA", row[3], row[4] if row[4] is not None else "Not calculated"] for row in src.iter_rows(min_row=14, max_row=15, values_only=True)], columns=["Model", "Test statistic", "df", "P", "BH-FDR"])
    contrasts = pd.DataFrame([[str(row[0]).replace("Macrophages", "Other macrophages"), row[1], ci_text(row[2], row[3]), row[4], row[5], row[6], row[7], row[8]] for row in src.iter_rows(min_row=20, max_row=25, values_only=True)], columns=["Disease-effect contrast", "NB β (natural log)", "NB 95% CI", "NB P", "NB six-contrast BH-FDR", "Voom β (log₂)", "Voom P", "Voom six-contrast BH-FDR"])
    model_map = {"full": "Full four-state model", "paired": "Complete-pair model"}
    target = pd.DataFrame([[model_map.get(row[0], row[0]), row[1], row[2], ci_text(row[3], row[4]), row[5]] for row in src.iter_rows(min_row=30, max_row=31, values_only=True)], columns=["Model", "Disease-effect contrast", "NB β (natural log)", "95% CI", "P"])
    ws = wb.create_sheet("S5_Lung")
    add_title(ws, "Supplementary Table S5. KCNE1 expression and disease-by-cell-state contrasts in the lung", '"Other macrophages" denotes the original atlas Macrophage class and is distinct from alveolar macrophages. NB coefficients are on the natural-log scale; voom coefficients are on the log₂ scale.')
    add_section(ws, 4, "Within-cell-state IPF–control expression")
    ws.cell(5, 1, "DESeq2 disease-only models; effects are log₂(IPF/control). Genome-wide BH-FDR is primary; four-state BH-FDR is secondary.")
    end1 = write_frame(ws, 6, within)
    add_section(ws, end1 + 2, "Omnibus disease-by-state interaction")
    ws.cell(end1 + 3, 1, "The negative-binomial model was compared with an additive model; missing values are not zero.")
    h2 = end1 + 4
    end2 = write_frame(ws, h2, omnibus)
    add_section(ws, end2 + 2, "All six disease-effect contrasts")
    ws.cell(end2 + 3, 1, 'Full model: 60 donors and 221 libraries; Other macrophages (atlas "Macrophage" class) is the reference. BH-FDR was calculated separately across the six NB and six voom contrasts.')
    h3 = end2 + 4
    end3 = write_frame(ws, h3, contrasts)
    add_section(ws, end3 + 2, "Target contrast in full and complete-pair models")
    ws.cell(end3 + 3, 1, 'The full model uses Other macrophages as the reference; the complete-pair model uses classical monocytes. Control is the disease reference. The overlapping models were not pooled.')
    h4 = end3 + 4
    end4 = write_frame(ws, h4, target)
    for h, e, formats in [
        (6, end1, {"Control, n": "0", "IPF, n": "0", "log₂FC": "0.000", "P": "0.00E+00", "Genome-wide BH-FDR": "0.00E+00", "Four-state BH-FDR": "0.00E+00"}),
        (h2, end2, {"Test statistic": "0.000", "P": "0.00E+00", "BH-FDR": "0.00E+00"}),
        (h3, end3, {"NB β (natural log)": "0.000", "NB P": "0.00E+00", "NB six-contrast BH-FDR": "0.00E+00", "Voom β (log₂)": "0.000", "Voom P": "0.00E+00", "Voom six-contrast BH-FDR": "0.00E+00"}),
        (h4, end4, {"NB β (natural log)": "0.000", "P": "0.00E+00"}),
    ]:
        apply_formats(ws, h, e, formats)
    style_sheet(ws, [6, h2, h3, h4], 7, landscape=True)
    ws.column_dimensions["A"].width = 46
    ws.column_dimensions["B"].width = 48
    for row in ws.iter_rows():
        for cell in row[:2]:
            cell.alignment = Alignment(wrap_text=True, vertical="top")

    args.output.parent.mkdir(parents=True, exist_ok=True)
    wb.save(args.output)


if __name__ == "__main__":
    main()
