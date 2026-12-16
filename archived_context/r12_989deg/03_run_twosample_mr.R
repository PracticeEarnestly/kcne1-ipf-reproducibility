#!/usr/bin/env Rscript
# Conservative two-sample MR screen for the frozen 989-gene DE panel.
# Adapted to tabular exposure/outcome inputs from the reviewed IMcompre_AS
# `function_uvmr_revised.R`; it reuses its safe heterogeneity/pleiotropy helpers.

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(TwoSampleMR)
  library(ieugwasr)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) {
  stop("Usage: 03_run_twosample_mr.R <run_dir> <imcompre_helper.R> <plink_bin> <eur_bfile_prefix>")
}
run_dir <- normalizePath(args[[1]], mustWork = TRUE)
helper_file <- normalizePath(args[[2]], mustWork = TRUE)
plink_bin <- normalizePath(args[[3]], mustWork = TRUE)
eur_bfile <- normalizePath(args[[4]], mustWork = FALSE)
source(helper_file)

tables_dir <- file.path(run_dir, "tables")
logs_dir <- file.path(run_dir, "logs")
dir.create(logs_dir, recursive = TRUE, showWarnings = FALSE)
setwd(logs_dir)

deg_file <- Sys.getenv("KCNE1_R12_DEG_FILE")
if (!nzchar(deg_file)) stop("Set KCNE1_R12_DEG_FILE to the frozen 989-gene table")
preclump_counts <- fread(file.path(tables_dir, "01_gene_preclump_counts.tsv"))
exposure <- fread(file.path(tables_dir, "01_exposure_preclump.tsv.gz"))
outcome <- fread(file.path(tables_dir, "02_finngen_R12_IPF_matching_outcome.tsv.gz"))
degs <- fread(deg_file)
stopifnot(nrow(degs) == 989L, uniqueN(degs$gene) == 989L)

numeric_exposure <- c("beta.exposure", "se.exposure", "pval.exposure", "samplesize.exposure")
numeric_outcome <- c("beta.outcome", "se.outcome", "pval.outcome")
for (column in numeric_exposure) exposure[, (column) := as.numeric(get(column))]
for (column in numeric_outcome) outcome[, (column) := as.numeric(get(column))]
# The public source extracts do not provide allele frequencies.  Explicit NA
# columns let TwoSampleMR apply its conservative "ambiguous palindromic" rule
# instead of treating a missing column as a malformed zero-length vector.
exposure[, eaf.exposure := NA_real_]
outcome[, eaf.outcome := NA_real_]
exposure <- exposure[is.finite(beta.exposure) & is.finite(se.exposure) & se.exposure > 0 & is.finite(pval.exposure)]
outcome <- outcome[is.finite(beta.outcome) & is.finite(se.outcome) & se.outcome > 0 & is.finite(pval.outcome)]

# A single global LD pruning pass is intentionally conservative: all retained
# instruments are pairwise independent in EUR 1000G, even across genes.  This
# avoids a token-gated API and avoids performing 989 unlogged per-gene clumps.
available <- exposure[SNP %in% outcome$SNP]
setorder(available, SNP, pval.exposure)
ranked_snps <- available[, .SD[1L], by = SNP]
clump_input <- data.frame(rsid = ranked_snps$SNP, pval = ranked_snps$pval.exposure, id = "global_conservative_prune")
clumped <- tryCatch(
  ieugwasr::ld_clump(
    clump_input,
    clump_kb = 10000,
    clump_r2 = 0.001,
    clump_p = 5e-8,
    pop = "EUR",
    bfile = eur_bfile,
    plink_bin = plink_bin
  ),
  error = function(error) stop("Local EUR LD pruning failed: ", conditionMessage(error))
)
retained_snps <- unique(clumped$rsid)
fwrite(data.table(SNP = retained_snps), file.path(tables_dir, "03_global_EUR_r2_0.001_retained_snps.tsv"), sep = "\t")
instrument_rows <- available[SNP %in% retained_snps]

base_status <- CJ(gene = degs$gene, source = c("DICE_blood_monocytes", "eQTLGen_phase1_whole_blood"), unique = TRUE)
setnames(preclump_counts, c("DICE_monocytes", "eQTLGen_whole_blood"), c("DICE_blood_monocytes", "eQTLGen_phase1_whole_blood"))
pre_long <- melt(preclump_counts, id.vars = "gene", variable.name = "source", value.name = "n_preclump")
status <- merge(base_status, pre_long, by = c("gene", "source"), all.x = TRUE)
status[is.na(n_preclump), n_preclump := 0L]
post_counts <- instrument_rows[, .(n_after_outcome_match_and_global_LD = .N), by = .(gene = source_gene, source)]
status <- merge(status, post_counts, by = c("gene", "source"), all.x = TRUE)
status[is.na(n_after_outcome_match_and_global_LD), n_after_outcome_match_and_global_LD := 0L]

all_methods <- list()
primary_results <- list()
heterogeneity <- list()
pleiotropy <- list()
harmonised_rows <- list()
counter <- 0L

for (source_name in unique(status$source)) {
  for (gene_name in degs$gene) {
    counter <- counter + 1L
    exp_dat <- as.data.frame(instrument_rows[source == source_name & source_gene == gene_name])
    if (nrow(exp_dat) == 0L) next
    exp_dat$id.exposure <- paste(source_name, gene_name, sep = "::")
    exp_dat$exposure <- gene_name
    out_dat <- as.data.frame(outcome[outcome$SNP %in% exp_dat$SNP])
    out_dat$id.outcome <- "FinnGen_R12_IPF"
    out_dat$outcome <- "FinnGen_R12_IPF"
    harmonised <- tryCatch(
      TwoSampleMR::harmonise_data(exp_dat, out_dat, action = 2),
      error = function(error) NULL
    )
    if (is.null(harmonised) || nrow(harmonised) == 0L) next
    harmonised <- harmonised[harmonised$mr_keep, , drop = FALSE]
    harmonised$F_statistic <- (harmonised$beta.exposure / harmonised$se.exposure)^2
    harmonised <- harmonised[is.finite(harmonised$F_statistic) & harmonised$F_statistic >= 10, , drop = FALSE]
    if (nrow(harmonised) == 0L) next
    harmonised$source <- source_name
    harmonised$gene <- gene_name
    harmonised_rows[[counter]] <- harmonised
    primary_method <- if (nrow(harmonised) == 1L) "mr_wald_ratio" else "mr_ivw"
    primary <- tryCatch(TwoSampleMR::mr(harmonised, method_list = primary_method), error = function(error) data.frame())
    # For a single valid IV, a Wald ratio is the only applicable MR estimate.
    # Avoid duplicate default-method and sensitivity calls that cannot add
    # information, while retaining an explicit not-applicable record.
    if (nrow(harmonised) == 1L) {
      all <- primary
      heterogeneity[[counter]] <- data.frame(source = source_name, gene = gene_name, note = "Not applicable: one harmonised instrument")
      pleiotropy[[counter]] <- data.frame(source = source_name, gene = gene_name, note = "Not applicable: fewer than three harmonised instruments")
    } else {
      all <- tryCatch(TwoSampleMR::mr(harmonised), error = function(error) data.frame())
      heterogeneity[[counter]] <- safe_heterogeneity(harmonised) |> mutate(source = source_name, gene = gene_name)
      pleiotropy[[counter]] <- safe_pleiotropy(harmonised) |> mutate(source = source_name, gene = gene_name)
    }
    if (nrow(primary) > 0L) {
      primary$source <- source_name
      primary$gene <- gene_name
      primary$min_F <- min(harmonised$F_statistic)
      primary$median_F <- median(harmonised$F_statistic)
      primary$OR <- exp(primary$b)
      primary$OR_lci95 <- exp(primary$b - 1.96 * primary$se)
      primary$OR_uci95 <- exp(primary$b + 1.96 * primary$se)
      primary_results[[counter]] <- primary
    }
    if (nrow(all) > 0L) {
      all$source <- source_name
      all$gene <- gene_name
      all_methods[[counter]] <- all
    }
  }
}

primary_table <- bind_rows(primary_results)
if (nrow(primary_table) > 0L) primary_table$FDR_BH <- p.adjust(primary_table$pval, method = "BH")
all_methods_table <- bind_rows(all_methods)
heterogeneity_table <- bind_rows(heterogeneity)
pleiotropy_table <- bind_rows(pleiotropy)
harmonised_table <- bind_rows(harmonised_rows)

if (nrow(primary_table) > 0L) {
  tested_counts <- primary_table[, c("source", "gene", "nsnp", "method", "pval", "FDR_BH")]
  setDT(tested_counts)
  setnames(tested_counts, "nsnp", "n_harmonised_Fge10")
  status <- merge(status, tested_counts, by = c("source", "gene"), all.x = TRUE)
} else {
  status[, `:=`(n_harmonised_Fge10 = NA_integer_, method = NA_character_, pval = NA_real_, FDR_BH = NA_real_)]
}
status[, analysis_status := fifelse(n_preclump == 0L, "NO_SOURCE_INSTRUMENT_P_LT_5E-8",
  fifelse(n_after_outcome_match_and_global_LD == 0L, "NO_OUTCOME_MATCH_OR_RETAINED_LD_INSTRUMENT",
  fifelse(is.na(n_harmonised_Fge10), "NOT_HARMONISABLE_OR_F_LT_10", "MR_TESTED")))]

fwrite(primary_table, file.path(tables_dir, "03_MR_primary.tsv"), sep = "\t")
fwrite(all_methods_table, file.path(tables_dir, "03_MR_all_methods.tsv"), sep = "\t")
fwrite(heterogeneity_table, file.path(tables_dir, "03_heterogeneity.tsv"), sep = "\t")
fwrite(pleiotropy_table, file.path(tables_dir, "03_egger_pleiotropy.tsv"), sep = "\t")
fwrite(status, file.path(tables_dir, "03_gene_source_screen_status.tsv"), sep = "\t")
fwrite(harmonised_table, file.path(tables_dir, "03_harmonised_instruments.tsv.gz"), sep = "\t")

notes <- data.table(
  item = c("frozen_DEGs", "primary_exposure", "complementary_exposure", "outcome", "LD_pruning", "MR_backend", "FDR_family", "MR_PRESSO"),
  value = c(
    "989 GSE233844 classical-monocyte DESeq2 FDR<0.05 genes",
    "DICE blood monocytes (source filename MONOCYTES.vcf; GRCh37; source-specific beta/P)",
    "eQTLGen phase I whole blood (2019-12-23 release; GRCh37; Z/sqrt(N) approximation)",
    "FinnGen R12 IPF local summary statistics; GRCh38; alt is effect allele",
    "single global conservative 1000 Genomes EUR r2<0.001 within 10 Mb; not per-gene clumping",
    "TwoSampleMR 0.7.9 using reviewed IMcompre_AS safety helpers",
    "BH across all successfully tested source-by-gene primary MR tests",
    "Deferred unless a BH-significant result with >=4 instruments is found; no causal claim is made"
  )
)
fwrite(notes, file.path(tables_dir, "03_analysis_notes.tsv"), sep = "\t")
writeLines(capture.output(sessionInfo()), file.path(run_dir, "environment", "R_sessionInfo.txt"))
cat("exposure_rows=", nrow(exposure), " outcome_rows=", nrow(outcome), " global_retained_snps=", length(retained_snps), " primary_tests=", nrow(primary_table), "\n", sep = "")
