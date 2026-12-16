args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) stop('Usage: run_deseq2_models.R counts.tsv.gz coldata.tsv all.tsv kcne1.tsv')

suppressPackageStartupMessages(library(DESeq2))

counts_file <- args[[1]]
coldata_file <- args[[2]]
all_file <- args[[3]]
kcne1_file <- args[[4]]
tab <- read.delim(counts_file, check.names = FALSE, stringsAsFactors = FALSE)
meta <- read.delim(coldata_file, check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(all(c('gene_id', 'gene_symbol', 'feature_type') %in% names(tab)))
stopifnot(all(c('donor', 'group', 'site') %in% names(meta)))
donors <- meta$donor
if (!identical(donors, names(tab)[-(1:3)])) stop('STOP: count columns do not match coldata donor order')
if (sum(tab$gene_symbol == 'KCNE1') != 1) stop('STOP: KCNE1 absent or non-unique in count input')
target_id <- tab$gene_id[tab$gene_symbol == 'KCNE1']

meta$group <- factor(meta$group, levels = c('Control', 'IPF'))
meta$site <- factor(meta$site, levels = c('Mexico City', 'New Haven', 'Chicago'))
if (any(is.na(meta$group)) || any(is.na(meta$site))) stop('STOP: unrecognised group or site')
rownames(meta) <- meta$donor
count_matrix <- as.matrix(tab[, -(1:3), drop = FALSE])
storage.mode(count_matrix) <- 'integer'
rownames(count_matrix) <- tab$gene_id
annotations <- tab[, 1:3, drop = FALSE]

fit_model <- function(model_name, formula_value) {
  dds <- DESeqDataSetFromMatrix(countData = count_matrix, colData = meta, design = formula_value)
  min_group <- min(table(meta$group))
  keep <- rowSums(counts(dds) >= 10) >= min_group
  dds <- dds[keep, ]
  if (!(target_id %in% rownames(dds))) stop(paste('STOP: KCNE1 filtered before', model_name))
  model_matrix <- model.matrix(formula_value, data = as.data.frame(colData(dds)))
  if (qr(model_matrix)$rank != ncol(model_matrix)) stop(paste('STOP: rank-deficient design for', model_name))
  dds <- DESeq(dds, quiet = TRUE)
  res <- results(dds, contrast = c('group', 'IPF', 'Control'), independentFiltering = TRUE)
  out <- as.data.frame(res)
  out$gene_id <- rownames(out)
  out <- merge(annotations, out, by = 'gene_id', all.y = TRUE, sort = FALSE)
  out$model <- model_name
  out$ci95_lo <- out$log2FoldChange - 1.96 * out$lfcSE
  out$ci95_hi <- out$log2FoldChange + 1.96 * out$lfcSE
  out <- out[, c('model', 'gene_id', 'gene_symbol', 'feature_type', 'log2FoldChange', 'lfcSE', 'ci95_lo', 'ci95_hi', 'stat', 'pvalue', 'padj')]
  names(out) <- c('model', 'gene_id', 'gene_symbol', 'feature_type', 'log2FC_IPF_minus_Control', 'lfcSE', 'ci95_lo', 'ci95_hi', 'wald_stat', 'p_value', 'FDR_genome_wide')
  out
}

out_unadjusted <- fit_model('unadjusted_group', ~ group)
out_site <- fit_model('site_adjusted', ~ site + group)
all_results <- rbind(out_unadjusted, out_site)
target <- all_results[all_results$gene_symbol == 'KCNE1', , drop = FALSE]
if (nrow(target) != 2) stop('STOP: expected exactly two KCNE1 results')
write.table(all_results, all_file, sep = '\t', quote = FALSE, row.names = FALSE)
write.table(target, kcne1_file, sep = '\t', quote = FALSE, row.names = FALSE)
