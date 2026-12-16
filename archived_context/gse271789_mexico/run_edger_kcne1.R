args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) stop("usage: run_edger_kcne1.R counts.tsv.gz coldata.tsv all.tsv kcne1.tsv")

suppressPackageStartupMessages(library(edgeR))
tab <- read.delim(args[[1]], check.names = FALSE, stringsAsFactors = FALSE)
meta <- read.delim(args[[2]], check.names = FALSE, stringsAsFactors = FALSE)
gene_id <- tab$gene_id
gene_symbol <- tab$gene_symbol
counts <- as.matrix(tab[, setdiff(colnames(tab), c("gene_id", "gene_symbol", "feature_type")), drop = FALSE])
storage.mode(counts) <- "integer"
rownames(meta) <- meta$donor
if (!identical(colnames(counts), rownames(meta))) stop("counts and metadata are not aligned")
group <- factor(meta$group, levels = c("Control", "IPF"))
if (any(is.na(group))) stop("invalid group values")
design <- model.matrix(~group)
y <- DGEList(counts = counts)
y <- calcNormFactors(y)
y <- estimateDisp(y, design)
fit <- glmQLFit(y, design)
test <- glmQLFTest(fit, coef = 2)
result <- test$table
result$gene_id <- gene_id
result$gene_symbol <- gene_symbol
result$FDR_genome_wide <- p.adjust(result$PValue, method = "BH")
result <- result[, c("gene_id", "gene_symbol", "logFC", "logCPM", "F", "PValue", "FDR_genome_wide")]
colnames(result)[colnames(result) == "logFC"] <- "log2FC_IPF_minus_Control"
colnames(result)[colnames(result) == "PValue"] <- "p_value"
write.table(result, args[[3]], sep = "\t", quote = FALSE, row.names = FALSE)
kcne1 <- result[result$gene_symbol == "KCNE1", c("gene_id", "gene_symbol", "log2FC_IPF_minus_Control", "p_value", "FDR_genome_wide")]
if (nrow(kcne1) != 1) stop("KCNE1 result was not unique")
write.table(kcne1, args[[4]], sep = "\t", quote = FALSE, row.names = FALSE)
