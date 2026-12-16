args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) stop("usage: run_deseq2_kcne1.R counts.tsv.gz coldata.tsv all.tsv kcne1.tsv")

suppressPackageStartupMessages(library(DESeq2))
tab <- read.delim(args[[1]], check.names = FALSE, stringsAsFactors = FALSE)
meta <- read.delim(args[[2]], check.names = FALSE, stringsAsFactors = FALSE)
gene_id <- tab$gene_id
gene_symbol <- tab$gene_symbol
counts <- as.matrix(tab[, setdiff(colnames(tab), c("gene_id", "gene_symbol", "feature_type")), drop = FALSE])
storage.mode(counts) <- "integer"
rownames(meta) <- meta$donor
if (!identical(colnames(counts), rownames(meta))) stop("counts and metadata are not aligned")
rownames(counts) <- gene_id
meta$group <- factor(meta$group, levels = c("Control", "IPF"))
dds <- DESeqDataSetFromMatrix(countData = counts, colData = meta, design = ~group)
dds <- DESeq(dds, quiet = TRUE)
res <- results(dds, contrast = c("group", "IPF", "Control"), independentFiltering = FALSE)
result <- data.frame(gene_id = gene_id, gene_symbol = gene_symbol,
                     log2FC_IPF_minus_Control = res$log2FoldChange,
                     ci95_lo = res$log2FoldChange - 1.96 * res$lfcSE,
                     ci95_hi = res$log2FoldChange + 1.96 * res$lfcSE,
                     p_value = res$pvalue,
                     FDR_genome_wide = p.adjust(res$pvalue, method = "BH"),
                     stringsAsFactors = FALSE)
write.table(result, args[[3]], sep = "\t", quote = FALSE, row.names = FALSE)
kcne1 <- result[result$gene_symbol == "KCNE1", ]
if (nrow(kcne1) != 1) stop("KCNE1 result was not unique")
write.table(kcne1, args[[4]], sep = "\t", quote = FALSE, row.names = FALSE)
