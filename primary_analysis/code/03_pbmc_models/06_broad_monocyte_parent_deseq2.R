#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(DESeq2))

stopifnot(as.character(packageVersion("DESeq2")) == "1.46.0")
stopifnot(getRversion() == "4.4.3")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
outdir <- normalizePath(args[[1]], mustWork = TRUE)
dir.create(file.path(outdir, "models"), showWarnings = FALSE)

counts_dt <- read.delim(gzfile(file.path(outdir, "broad_monocytes_counts.tsv.gz")), check.names = FALSE)
genes <- counts_dt[[1]]
counts <- as.matrix(counts_dt[, -1])
rownames(counts) <- genes
storage.mode(counts) <- "integer"
coldata <- read.delim(
  file.path(outdir, "broad_monocytes_coldata.tsv"),
  check.names = FALSE,
  colClasses = c(patient_id = "character")
)
coldata <- coldata[match(colnames(counts), coldata$patient_id), ]
stopifnot(identical(colnames(counts), coldata$patient_id))
stopifnot(ncol(counts) == 38L, !anyNA(coldata[, c("age", "sex", "disease_group")]))

rows <- list()
families <- list()
for (model in c("unadjusted", "adjusted")) {
  group <- factor(ifelse(coldata$disease_group == "Control", "Control", "IPF"), levels = c("Control", "IPF"))
  age_center <- if (model == "adjusted") mean(coldata$age) else 0
  age <- if (model == "adjusted") coldata$age - age_center else coldata$age
  sex <- factor(coldata$sex, levels = c("Female", "Male"))
  design_data <- data.frame(group = group, age = age, sex = sex, row.names = coldata$patient_id)
  formula <- if (model == "unadjusted") ~ group else ~ age + sex + group
  design_matrix <- model.matrix(formula, design_data)
  stopifnot(qr(design_matrix)$rank == ncol(design_matrix))
  stopifnot(sum(group == "Control") == 13L, sum(group == "IPF") == 25L)

  warnings <- character()
  fit <- withCallingHandlers({
    dds <- DESeqDataSetFromMatrix(countData = counts, colData = design_data, design = formula)
    dds <- DESeq(dds, quiet = TRUE)
    result <- results(dds, contrast = c("group", "IPF", "Control"))
    list(dds = dds, result = result)
  }, warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  })

  table <- as.data.frame(fit$result)
  table$gene <- rownames(table)
  table$CI_low <- table$log2FoldChange - qnorm(0.975) * table$lfcSE
  table$CI_high <- table$log2FoldChange + qnorm(0.975) * table$lfcSE
  table <- table[, c("gene", "log2FoldChange", "lfcSE", "CI_low", "CI_high", "baseMean", "stat", "pvalue", "padj")]
  names(table) <- c("gene", "log2FC", "lfcSE", "CI_low", "CI_high", "baseMean", "stat", "pval", "FDR")
  con <- gzfile(file.path(outdir, paste0("broad_monocytes_", model, "_all_genes.tsv.gz")), "wt")
  write.table(table, con, sep = "\t", quote = FALSE, row.names = FALSE)
  close(con)

  kcne1 <- table[table$gene == "KCNE1", ]
  stopifnot(nrow(kcne1) == 1L, is.finite(kcne1$log2FC), is.finite(kcne1$pval))
  kcne1$model <- model
  kcne1$n_Control <- 13L
  kcne1$n_IPF <- 25L
  kcne1$n_cells <- sum(coldata$n_cells)
  kcne1$genes_input <- nrow(counts)
  rows[[model]] <- kcne1
  families[[model]] <- data.frame(
    model = model,
    input_genes = nrow(counts),
    tested_P = sum(!is.na(table$pval)),
    tested_FDR = sum(!is.na(table$FDR)),
    design_rank = qr(design_matrix)$rank,
    age_center = age_center,
    independent_filter_alpha = metadata(fit$result)$alpha,
    independent_filter_threshold = unname(metadata(fit$result)$filterThreshold),
    KCNE1_beta_converged = mcols(fit$dds)["KCNE1", "betaConv"],
    warnings = paste(unique(warnings), collapse = " | ")
  )
  saveRDS(
    list(fit = fit$dds, results = fit$result, design = design_matrix, age_center = age_center),
    file.path(outdir, "models", paste0("broad_monocytes_", model, ".rds")),
    compress = TRUE
  )
}

write.table(do.call(rbind, rows), file.path(outdir, "KCNE1_broad_monocytes_models.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, families), file.path(outdir, "model_qa.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
capture.output(sessionInfo(), file = file.path(outdir, "R_session.txt"))
print(do.call(rbind, rows))

