#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(DESeq2)
  library(data.table)
})
stopifnot(getRversion() == "4.4.3", as.character(packageVersion("DESeq2")) == "1.46.0")
options(digits = 17)
set.seed(20261211)

args <- commandArgs(trailingOnly = TRUE)
ana_dir <- args[1]
repro_dir <- args[2]

read_counts <- function(p) {
  d <- fread(p, header = TRUE, check.names = FALSE)
  x <- as.matrix(d[, -1, with = FALSE])
  rownames(x) <- d[[1]]
  storage.mode(x) <- "integer"
  x
}

fit_one <- function(cnt, md, design, label, gene = "KCNE1", omit = NA_character_) {
  warns <- character()
  res_obj <- withCallingHandlers({
    dds <- DESeqDataSetFromMatrix(cnt, md, design)
    dds <- DESeq(dds, quiet = TRUE)
    r_nat <- results(dds, contrast = c("disease", "IPF", "Control"))
    r_nof <- results(dds, contrast = c("disease", "IPF", "Control"), independentFiltering = FALSE, cooksCutoff = FALSE, alpha = 0.05)
    list(dds = dds, r_nat = as.data.frame(r_nat), r_nof = as.data.frame(r_nof))
  }, warning = function(w) {
    warns <<- c(warns, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  rn <- res_obj$r_nat[gene, ]
  rf <- res_obj$r_nof[gene, ]
  bh_all_nat <- p.adjust(res_obj$r_nat$pvalue, method = "BH")[which(rownames(res_obj$r_nat) == gene)]
  bh_all_nof <- p.adjust(res_obj$r_nof$pvalue, method = "BH")[which(rownames(res_obj$r_nof) == gene)]
  data.frame(
    model = label,
    gene = gene,
    omitted_donor = omit,
    n_control = sum(md$disease == "Control"),
    n_ipf = sum(md$disease == "IPF"),
    n_genes_tested = nrow(cnt),
    n_finite_P_default_cooks = sum(!is.na(res_obj$r_nat$pvalue)),
    baseMean = rf$baseMean,
    log2FoldChange = rf$log2FoldChange,
    lfcSE = rf$lfcSE,
    CI_low = rf$log2FoldChange - qnorm(0.975) * rf$lfcSE,
    CI_high = rf$log2FoldChange + qnorm(0.975) * rf$lfcSE,
    stat = rf$stat,
    pvalue = rf$pvalue,
    FDR_native_default = rn$padj,
    FDR_all_finite_P = bh_all_nat,
    FDR_no_filter_no_cooks = bh_all_nof,
    beta_converged = mcols(res_obj$dds)[gene, "betaConv"],
    warnings = paste(unique(warns), collapse = " | "),
    stringsAsFactors = FALSE
  )
}

# 1. Verify exact reproduction of published broad_monocytes baseline first
broad <- read_counts(file.path(repro_dir, "data/processed/broad_monocytes_parent/broad_monocytes_counts.tsv.gz"))
bm <- fread(file.path(repro_dir, "data/processed/broad_monocytes_parent/broad_monocytes_coldata.tsv"), data.table = FALSE, colClasses = c(patient_id = "character"))
rownames(bm) <- bm$patient_id
bm <- bm[colnames(broad), ]
bm$age <- bm$age - mean(bm$age)
bm$sex <- factor(bm$sex, levels = c("Female", "Male"))
bm$disease <- factor(ifelse(bm$disease_group == "Control", "Control", "IPF"), levels = c("Control", "IPF"))
b_chk <- fit_one(broad, bm, ~ age + sex + disease, "broad_baseline_check")
stopifnot(abs(b_chk$log2FoldChange - 0.757907851571583) < 1e-7)
stopifnot(abs(b_chk$FDR_native_default - 0.0165664470295433) < 1e-7)
stopifnot(abs(b_chk$FDR_all_finite_P - 0.023137617966901) < 1e-7)
cat("Broad baseline exact reproduction PASS\n")

# 2. Pure marker-guided monocytes (46,310 singlets; excluding DC & mixed-expression)
pure <- read_counts(file.path(ana_dir, "pure_monocytes_46310_counts.tsv"))
pm <- fread(file.path(ana_dir, "pure_monocytes_46310_coldata.tsv"), data.table = FALSE, colClasses = c(patient_id = "character"))
rownames(pm) <- pm$patient_id
pm <- pm[colnames(pure), ]
stopifnot(identical(rownames(pm), colnames(pure)))
pm$age <- pm$age - mean(pm$age)
pm$sex <- factor(pm$sex, levels = c("Female", "Male"))
pm$disease <- factor(pm$disease, levels = c("Control", "IPF"))

# Match broad_monocytes >=9 nonzero donors gene filter
pure_f <- pure[rowSums(pure > 0) >= 9, , drop = FALSE]
cat("Pure monocytes filtered genes (>=9 nonzero donors):", nrow(pure_f), "\n")

r_adj <- fit_one(pure_f, pm, ~ age + sex + disease, "pure_monocytes_age_sex_adjusted", "KCNE1")
r_dis <- fit_one(pure_f, pm, ~ disease, "pure_monocytes_disease_only", "KCNE1")
r_kcnq1 <- fit_one(pure_f, pm, ~ age + sex + disease, "pure_monocytes_age_sex_adjusted_KCNQ1", "KCNQ1")

# Also check with exact marker-guided subset filter (count >= 10 in >= max(3, ceil(0.25*38))=10 donors) as rule cross-check
pure_f10 <- pure[rowSums(pure >= 10) >= 10, , drop = FALSE]
r_adj10 <- fit_one(pure_f10, pm, ~ age + sex + disease, "pure_monocytes_age_sex_adjusted_ge10_in_10", "KCNE1")

# 38-donor leave-one-donor-out on pure_monocytes_age_sex_adjusted
loo_rows <- parallel::mclapply(rownames(pm), function(id) {
  keep <- rownames(pm) != id
  m <- pm[keep, , drop = FALSE]
  m$age <- m$age - mean(m$age)
  fit_one(pure_f[, keep, drop = FALSE], m, ~ age + sex + disease, "pure_monocytes_LOO", "KCNE1", omit = id)
}, mc.cores = 4L, mc.preschedule = FALSE)
stopifnot(!any(vapply(loo_rows, inherits, logical(1), "try-error")))

out_main <- rbindlist(list(b_chk, r_adj, r_dis, r_adj10, r_kcnq1), fill = TRUE)
fwrite(out_main, file.path(ana_dir, "pure_monocytes_DESeq2_results.tsv"), sep = "\t")
fwrite(rbindlist(loo_rows, fill = TRUE), file.path(ana_dir, "pure_monocytes_LOO_results.tsv"), sep = "\t")

print(out_main[, .(model, gene, n_genes_tested, log2FoldChange, CI_low, CI_high, pvalue, FDR_native_default, FDR_all_finite_P, beta_converged)])
loo_dt <- rbindlist(loo_rows, fill = TRUE)
cat(sprintf("Pure-monocyte LOO (n=38): log2FC [%.4f, %.4f], native FDR [%.5f, %.5f], all-finite-P FDR [%.5f, %.5f], n_all_finite_ge005=%d\n",
            min(loo_dt$log2FoldChange), max(loo_dt$log2FoldChange),
            min(loo_dt$FDR_native_default), max(loo_dt$FDR_native_default),
            min(loo_dt$FDR_all_finite_P), max(loo_dt$FDR_all_finite_P),
            sum(loo_dt$FDR_all_finite_P >= 0.05)))
