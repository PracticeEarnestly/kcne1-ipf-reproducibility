#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(DESeq2))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: run_gse135893_deseq2.R <run_dir>")
run_dir <- normalizePath(args[[1]], mustWork = TRUE)
counts_path <- file.path(run_dir, "objects", "GSE135893_author_label_subject_pseudobulk_raw_counts.csv.gz")
coldata_path <- file.path(run_dir, "tables", "GSE135893_author_label_pseudobulk_coldata.tsv")
for (path in c(counts_path, coldata_path)) if (!file.exists(path)) stop("Missing input: ", path)

counts_df <- read.csv(gzfile(counts_path), check.names = FALSE, stringsAsFactors = FALSE)
coldata <- read.delim(coldata_path, check.names = FALSE, stringsAsFactors = FALSE)
if (!all(c("feature_index", "gene_symbol") %in% names(counts_df))) stop("Count table lacks feature annotation")
if (anyDuplicated(counts_df$feature_index) || sum(counts_df$gene_symbol == "KCNE1") != 1L) stop("Expected unique features and one KCNE1 row")
if (!identical(names(counts_df)[-(1:2)], coldata$sample)) stop("Count columns and coldata samples do not align")

cell_types <- c("Monocytes", "Macrophages", "Proliferating Macrophages")
all_results <- list()
target_results <- list()
qa <- list()
for (cell_type in cell_types) {
  meta <- coldata[coldata$cell_type == cell_type, , drop = FALSE]
  meta$disease <- factor(meta$disease, levels = c("Control", "IPF"))
  if (anyNA(meta$disease) || any(meta$n_cells < 10L)) stop("Invalid metadata for ", cell_type)
  if (sum(meta$disease == "Control") < 2L || sum(meta$disease == "IPF") < 2L) stop("Insufficient donors for ", cell_type)
  count_matrix <- as.matrix(counts_df[, meta$sample, drop = FALSE])
  storage.mode(count_matrix) <- "integer"
  if (any(count_matrix < 0)) stop("Invalid raw counts for ", cell_type)
  rownames(count_matrix) <- counts_df$feature_index
  detected_fraction <- rowMeans(count_matrix > 0)
  keep <- detected_fraction >= 0.25
  if (!keep[which(counts_df$gene_symbol == "KCNE1")]) stop("KCNE1 excluded by detection filter in ", cell_type)
  dds <- DESeqDataSetFromMatrix(countData = count_matrix[keep, , drop = FALSE], colData = meta, design = ~ disease)
  dds <- DESeq(dds, quiet = TRUE)
  res <- as.data.frame(results(dds, contrast = c("disease", "IPF", "Control")))
  res$feature_index <- rownames(res)
  res$gene_symbol <- counts_df$gene_symbol[match(res$feature_index, counts_df$feature_index)]
  res$cell_type <- cell_type
  res$n_control <- sum(meta$disease == "Control")
  res$n_ipf <- sum(meta$disease == "IPF")
  res$detected_fraction <- detected_fraction[match(res$feature_index, counts_df$feature_index)]
  res <- res[, c("cell_type", "feature_index", "gene_symbol", "n_control", "n_ipf", "detected_fraction", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")]
  all_results[[cell_type]] <- res
  target <- res[res$gene_symbol == "KCNE1", , drop = FALSE]
  if (nrow(target) != 1L) stop("No unique KCNE1 result for ", cell_type)
  target_results[[cell_type]] <- target
  qa[[cell_type]] <- data.frame(cell_type = cell_type, n_control = sum(meta$disease == "Control"), n_ipf = sum(meta$disease == "IPF"), n_genes_tested = sum(keep), KCNE1_retained = TRUE, status = "PASS")
}

all_results <- do.call(rbind, all_results)
target <- do.call(rbind, target_results)
target$KCNE1_BH_across_author_labels <- p.adjust(target$pvalue, method = "BH")
names(target)[names(target) == "log2FoldChange"] <- "DESeq2_log2FC_IPF_minus_Control"
names(target)[names(target) == "pvalue"] <- "DESeq2_P"
names(target)[names(target) == "padj"] <- "DESeq2_FDR_genomewide"
write.table(all_results, file.path(run_dir, "tables", "GSE135893_DESeq2_full_results.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(target, file.path(run_dir, "tables", "GSE135893_KCNE1_DESeq2.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, qa), file.path(run_dir, "qa", "GSE135893_DESeq2_qc.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(run_dir, "environment", "GSE135893_DESeq2_sessionInfo.txt"))
print(target)
