#!/usr/bin/env Rscript
# Refit the accepted marker-guided monocyte-state pseudobulks after sample-wise
# doublet exclusion. Both models use identical libraries and gene filtering;
# the adjusted model is primary and the group-only model is a sensitivity model.
suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
})

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
input_dir <- normalizePath(args[[1]])
output_dir <- args[[2]]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

counts_dt <- fread(file.path(input_dir, "manual_monocyte_state_raw_counts.tsv.gz"))
gene <- counts_dt[[1]]
counts <- as.matrix(counts_dt[, -1])
rownames(counts) <- gene
coldata <- fread(file.path(input_dir, "manual_monocyte_state_coldata.tsv"))
coldata[, sample := as.character(sample)]
coldata[, patient_id := as.character(patient_id)]

states <- c("Classical_Monocyte", "Intermediate_Monocyte", "Nonclassical_Monocyte")
summary_rows <- list()
named_rows <- list()

for (state in states) {
  md <- coldata[cell_state == state & eligible_minimum_cells == TRUE]
  y <- counts[, md$sample, drop = FALSE]
  stopifnot(identical(colnames(y), md$sample))
  keep_gene <- rowSums(y >= 10) >= max(3, ceiling(0.25 * ncol(y)))
  y <- round(y[keep_gene, , drop = FALSE])

  for (model in c("age_sex_adjusted", "group_only")) {
    design_data <- data.frame(
      disease = factor(md$disease, levels = c("Control", "IPF")),
      age_centered = md$age_years - mean(md$age_years),
      sex = factor(md$sex, levels = c("Female", "Male")),
      row.names = md$sample
    )
    design_formula <- if (model == "age_sex_adjusted") ~ age_centered + sex + disease else ~ disease
    design_matrix <- model.matrix(design_formula, design_data)
    stopifnot(qr(design_matrix)$rank == ncol(design_matrix))

    dds <- DESeqDataSetFromMatrix(y, design_data, design_formula)
    dds <- DESeq(dds, quiet = TRUE)
    rr <- results(dds, contrast = c("disease", "IPF", "Control"), independentFiltering = FALSE)
    out <- as.data.table(as.data.frame(rr), keep.rownames = "gene")
    setnames(out, c("log2FoldChange", "pvalue", "padj"), c("log2FC", "P", "FDR"))
    out[, `:=`(
      CI_low = log2FC - qnorm(0.975) * lfcSE,
      CI_high = log2FC + qnorm(0.975) * lfcSE,
      cell_state = state,
      model = model,
      n_control = sum(design_data$disease == "Control"),
      n_IPF = sum(design_data$disease == "IPF"),
      tested_genes = sum(is.finite(P))
    )]
    fwrite(out, file.path(output_dir, paste0(state, "_DESeq2_", model, "_genomewide.tsv.gz")), sep = "\t")
    kc <- out[gene == "KCNE1"]
    stopifnot(nrow(kc) == 1)
    summary_rows[[paste(state, model)]] <- kc
    named_rows[[paste(state, model)]] <- out[gene %in% c("KCNE1", "PSMB1", "ZNF672")]
  }
}

fwrite(rbindlist(summary_rows, fill = TRUE), file.path(output_dir, "manual_monocyte_state_two_model_summary.tsv"), sep = "\t")
fwrite(rbindlist(named_rows, fill = TRUE), file.path(output_dir, "named_three_manual_monocyte_state_two_models.tsv"), sep = "\t")
capture.output(sessionInfo(), file = file.path(output_dir, "R_two_model_sessionInfo.txt"))
