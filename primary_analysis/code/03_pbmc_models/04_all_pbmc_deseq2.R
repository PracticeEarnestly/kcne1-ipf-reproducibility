#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(DESeq2)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: 02_fit_all_pbmc_deseq2.R <discovery_dir> <environment_dir>")
outdir <- normalizePath(args[[1]], mustWork = TRUE)
envdir <- normalizePath(args[[2]], mustWork = TRUE)

counts_path <- file.path(outdir, "all_PBMC_donor_raw_counts.tsv.gz")
coldata_path <- file.path(outdir, "all_PBMC_donor_coldata.tsv")

counts_dt <- fread(counts_path, header = TRUE, check.names = FALSE)
gene_col <- names(counts_dt)[1]
genes <- counts_dt[[gene_col]]
counts <- as.matrix(counts_dt[, -1, with = FALSE])
rownames(counts) <- genes
storage.mode(counts) <- "integer"

coldata <- fread(coldata_path, data.table = FALSE, colClasses = c(patient_id = "character"))
rownames(coldata) <- coldata$patient_id
if (!identical(colnames(counts), rownames(coldata))) stop("Counts/metadata donor order mismatch")
if (anyNA(coldata[, c("age_years", "sex", "disease")])) stop("Missing primary-model covariates")
coldata$age_centered <- coldata$age_years - mean(coldata$age_years)
coldata$sex <- relevel(factor(coldata$sex), ref = "Female")
coldata$disease <- relevel(factor(coldata$disease), ref = "Control")

minimum_nonzero <- max(3L, floor(0.25 * ncol(counts)))
keep <- rowSums(counts > 0) >= minimum_nonzero
filtered <- counts[keep, , drop = FALSE]
if (nrow(filtered) < 1000L) stop("Implausibly small filtered gene universe")

fit_one <- function(design_formula, label) {
  dds <- DESeqDataSetFromMatrix(countData = filtered, colData = coldata, design = design_formula)
  dds <- DESeq(dds, quiet = TRUE)
  rr <- results(
    dds,
    contrast = c("disease", "IPF", "Control"),
    independentFiltering = FALSE,
    cooksCutoff = FALSE,
    alpha = 0.05
  )
  tab <- as.data.frame(rr)
  tab$gene_symbol <- rownames(tab)
  tab$BH_FDR_explicit <- NA_real_
  ok <- is.finite(tab$pvalue)
  tab$BH_FDR_explicit[ok] <- p.adjust(tab$pvalue[ok], method = "BH")
  tab$ci95_low <- tab$log2FoldChange - 1.96 * tab$lfcSE
  tab$ci95_high <- tab$log2FoldChange + 1.96 * tab$lfcSE
  tab$nonzero_donors <- rowSums(filtered > 0)[tab$gene_symbol]
  tab <- tab[, c("gene_symbol", "baseMean", "log2FoldChange", "lfcSE", "ci95_low", "ci95_high", "stat", "pvalue", "BH_FDR_explicit", "nonzero_donors")]
  tab <- tab[order(tab$pvalue, na.last = TRUE), ]
  fwrite(tab, file.path(outdir, paste0("all_PBMC_DESeq2_", label, "_genomewide.tsv.gz")), sep = "\t")
  tab
}

adjusted <- fit_one(~ age_centered + sex + disease, "age_sex_adjusted")
group_only <- fit_one(~ disease, "group_only")

degs <- adjusted[is.finite(adjusted$BH_FDR_explicit) & adjusted$BH_FDR_explicit < 0.05, ]
fwrite(degs, file.path(outdir, "all_PBMC_DEGs_age_sex_adjusted_BH05.tsv"), sep = "\t")

named <- c("PSMB1", "ZNF672", "KCNE1")
named_status <- merge(
  data.frame(gene_symbol = named, requested_order = seq_along(named)),
  adjusted,
  by = "gene_symbol",
  all.x = TRUE,
  sort = FALSE
)
names(named_status)[names(named_status) != "gene_symbol" & names(named_status) != "requested_order"] <- paste0(names(named_status)[names(named_status) != "gene_symbol" & names(named_status) != "requested_order"], "_adjusted")
named_status <- merge(named_status, group_only[, c("gene_symbol", "log2FoldChange", "pvalue", "BH_FDR_explicit")], by = "gene_symbol", all.x = TRUE, sort = FALSE)
setnames(named_status, c("log2FoldChange", "pvalue", "BH_FDR_explicit"), c("log2FoldChange_group_only", "pvalue_group_only", "BH_FDR_group_only"))
named_status <- named_status[order(named_status$requested_order), ]
named_status$passes_global_DEG_BH05 <- is.finite(named_status$BH_FDR_explicit_adjusted) & named_status$BH_FDR_explicit_adjusted < 0.05
fwrite(named_status, file.path(outdir, "named_three_global_PBMC_status.tsv"), sep = "\t")

summary <- data.frame(
  metric = c(
    "donors_total", "donors_control", "donors_ipf", "genes_input",
    "minimum_nonzero_donors", "genes_tested", "finite_primary_pvalues",
    "primary_DEGs_BH05", "primary_DEGs_up", "primary_DEGs_down"
  ),
  value = c(
    nrow(coldata), sum(coldata$disease == "Control"), sum(coldata$disease == "IPF"),
    nrow(counts), minimum_nonzero, nrow(filtered), sum(is.finite(adjusted$pvalue)),
    nrow(degs), sum(degs$log2FoldChange > 0), sum(degs$log2FoldChange < 0)
  )
)
fwrite(summary, file.path(outdir, "all_PBMC_DESeq2_summary.tsv"), sep = "\t")

writeLines(capture.output(sessionInfo()), file.path(envdir, "R_DESeq2_sessionInfo.txt"))
