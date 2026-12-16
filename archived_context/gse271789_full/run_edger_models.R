args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) stop('Usage: run_edger_models.R counts.tsv.gz coldata.tsv all.tsv kcne1.tsv')

suppressPackageStartupMessages(library(edgeR))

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
count_matrix <- as.matrix(tab[, -(1:3), drop = FALSE])
storage.mode(count_matrix) <- 'integer'
rownames(count_matrix) <- tab$gene_id
annotations <- tab[, 1:3, drop = FALSE]

fit_model <- function(model_name, design) {
  if (qr(design)$rank != ncol(design)) stop(paste('STOP: rank-deficient design for', model_name))
  group_coef <- which(colnames(design) == 'groupIPF')
  if (length(group_coef) != 1) stop(paste('STOP: cannot identify IPF coefficient for', model_name))
  y <- DGEList(counts = count_matrix)
  keep <- filterByExpr(y, design = design)
  if (!any(keep)) stop(paste('STOP: no genes retained for', model_name))
  y <- y[keep, , keep.lib.sizes = FALSE]
  if (!(target_id %in% rownames(y))) stop(paste('STOP: KCNE1 filtered before', model_name))
  y <- calcNormFactors(y)
  y <- estimateDisp(y, design)
  fit <- glmQLFit(y, design)
  test <- glmQLFTest(fit, coef = group_coef)
  out <- topTags(test, n = Inf, sort.by = 'none')$table
  out$gene_id <- rownames(out)
  out <- merge(annotations, out, by = 'gene_id', all.y = TRUE, sort = FALSE)
  out$model <- model_name
  out <- out[, c('model', 'gene_id', 'gene_symbol', 'feature_type', 'logFC', 'logCPM', 'F', 'PValue', 'FDR')]
  names(out) <- c('model', 'gene_id', 'gene_symbol', 'feature_type', 'log2FC_IPF_minus_Control', 'logCPM', 'QLF_F', 'p_value', 'FDR_genome_wide')
  out
}

out_unadjusted <- fit_model('unadjusted_group', model.matrix(~ group, data = meta))
out_site <- fit_model('site_adjusted', model.matrix(~ site + group, data = meta))
all_results <- rbind(out_unadjusted, out_site)
target <- all_results[all_results$gene_symbol == 'KCNE1', , drop = FALSE]
if (nrow(target) != 2) stop('STOP: expected exactly two KCNE1 results')
write.table(all_results, all_file, sep = '\t', quote = FALSE, row.names = FALSE)
write.table(target, kcne1_file, sep = '\t', quote = FALSE, row.names = FALSE)
