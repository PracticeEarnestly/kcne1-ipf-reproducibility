#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(edgeR))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: run_gse135893_edger.R <run_dir>")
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
  storage.mode(count_matrix) <- "numeric"
  if (any(count_matrix < 0) || any(abs(count_matrix - round(count_matrix)) > 0)) stop("Invalid raw counts for ", cell_type)
  rownames(count_matrix) <- counts_df$feature_index
  detected_fraction <- rowMeans(count_matrix > 0)
  keep <- detected_fraction >= 0.25
  if (!keep[which(counts_df$gene_symbol == "KCNE1")]) stop("KCNE1 excluded by detection filter in ", cell_type)
  y <- DGEList(counts = count_matrix[keep, , drop = FALSE], genes = counts_df[keep, c("feature_index", "gene_symbol")])
  design <- model.matrix(~ meta$disease)
  colnames(design) <- c("Intercept", "IPF_minus_Control")
  y <- calcNormFactors(y)
  y <- estimateDisp(y, design)
  fit <- glmQLFit(y, design, robust = FALSE)
  test <- glmQLFTest(fit, coef = "IPF_minus_Control")
  tab <- topTags(test, n = Inf, sort.by = "none")$table
  tab$feature_index <- rownames(tab)
  tab$gene_symbol <- y$genes$gene_symbol[match(tab$feature_index, y$genes$feature_index)]
  tab$cell_type <- cell_type
  tab$n_control <- sum(meta$disease == "Control")
  tab$n_ipf <- sum(meta$disease == "IPF")
  tab$detected_fraction <- detected_fraction[match(tab$feature_index, counts_df$feature_index)]
  tab <- tab[, c("cell_type", "feature_index", "gene_symbol", "n_control", "n_ipf", "detected_fraction", "logFC", "logCPM", "F", "PValue", "FDR")]
  all_results[[cell_type]] <- tab
  target <- tab[tab$gene_symbol == "KCNE1", , drop = FALSE]
  if (nrow(target) != 1L) stop("No unique KCNE1 result for ", cell_type)
  target_results[[cell_type]] <- target
  qa[[cell_type]] <- data.frame(cell_type = cell_type, n_control = sum(meta$disease == "Control"), n_ipf = sum(meta$disease == "IPF"), n_genes_tested = sum(keep), KCNE1_retained = TRUE, status = "PASS")
}

all_results <- do.call(rbind, all_results)
target <- do.call(rbind, target_results)
target$KCNE1_BH_across_author_labels <- p.adjust(target$PValue, method = "BH")
names(target)[names(target) == "logFC"] <- "edgeR_log2FC_IPF_minus_Control"
names(target)[names(target) == "PValue"] <- "edgeR_P"
names(target)[names(target) == "FDR"] <- "edgeR_FDR_genomewide"
write.table(all_results, file.path(run_dir, "tables", "GSE135893_edgeR_full_results.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(target, file.path(run_dir, "tables", "GSE135893_KCNE1_edgeR.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, qa), file.path(run_dir, "qa", "GSE135893_edgeR_qc.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(run_dir, "environment", "GSE135893_edgeR_sessionInfo.txt"))
print(target)
