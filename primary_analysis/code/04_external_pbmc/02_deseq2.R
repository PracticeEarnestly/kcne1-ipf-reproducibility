#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("Usage: run_deseq2_kcne1.R <counts.tsv.gz> <coldata.tsv> <out_dir>")
counts_path <- args[[1]]
coldata_path <- args[[2]]
out_dir <- args[[3]]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages(library(DESeq2))

counts <- as.matrix(read.delim(counts_path, row.names = 1, check.names = FALSE))
coldata <- read.delim(coldata_path, check.names = FALSE, stringsAsFactors = FALSE)
rownames(coldata) <- coldata$donor_id
coldata <- coldata[colnames(counts), , drop = FALSE]
if (any(is.na(coldata$donor_id)) || !identical(colnames(counts), rownames(coldata))) stop("counts and coldata are not aligned")
if (!all(coldata$disease_group %in% c("Control", "IPF"))) stop("unexpected disease groups")
coldata$group <- factor(coldata$disease_group, levels = c("Control", "IPF"))
keep_gene <- rowSums(counts > 0) >= max(3, ceiling(0.25 * ncol(counts)))
if (!keep_gene[["KCNE1"]]) stop("KCNE1 failed prespecified expressed-gene filter")
counts <- counts[keep_gene, , drop = FALSE]
dds <- DESeqDataSetFromMatrix(countData = round(counts), colData = coldata, design = ~ group)
dds <- DESeq(dds, quiet = TRUE)
res <- as.data.frame(results(dds, contrast = c("group", "IPF", "Control")))
res$gene <- rownames(res)
result <- res[, c("gene", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")]
names(result) <- c("gene", "log2FC_IPF_minus_Control", "lfcSE", "Wald_statistic", "p_value", "FDR_genome_wide")
result$ci95_lo <- result$log2FC_IPF_minus_Control - 1.96 * result$lfcSE
result$ci95_hi <- result$log2FC_IPF_minus_Control + 1.96 * result$lfcSE
result$n_control <- sum(coldata$group == "Control")
result$n_ipf <- sum(coldata$group == "IPF")
result$n_genes_tested <- nrow(result)
target <- result[result$gene == "KCNE1", , drop = FALSE]
if (nrow(target) != 1) stop("KCNE1 result is missing or duplicated")
write.table(result, gzfile(file.path(out_dir, "deseq2_full.tsv.gz")), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(target, file.path(out_dir, "deseq2_KCNE1.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("DESeq2 KCNE1 log2FC=%.6f p=%.6g FDR=%.6g\n", target$log2FC_IPF_minus_Control, target$p_value, target$FDR_genome_wide))
