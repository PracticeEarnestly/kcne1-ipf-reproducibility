#!/usr/bin/env Rscript

# Approved GSE136831 KCNE1 disease-by-cell-state interaction analysis.
# The final NB model is in 03_nb_interaction.R; this script contains only voom.
# Sensitivity: limma-voom with limma::duplicateCorrelation(subject).
# No single-cell QC, reclustering, or label reassignment occurs in this run.

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: run_gse136831_kcne1_interaction.R <run_dir>")
run_dir <- normalizePath(args[[1]], mustWork = TRUE)
for (d in c("tables", "figures", "qa", "logs", "environment", "manifests")) {
  dir.create(file.path(run_dir, d), recursive = TRUE, showWarnings = FALSE)
}
sink(file.path(run_dir, "logs", "run_gse136831_kcne1_interaction.log"), split = TRUE)
on.exit(sink(), add = TRUE)

source_root <- Sys.getenv("KCNE1_SOURCE_ROOT", unset = "")
if (!nzchar(source_root)) stop("Set KCNE1_SOURCE_ROOT to the frozen whole-transcriptome source directory; this reference script is not run by finalization.")
counts_path <- file.path(source_root, "objects", "GSE136831_myeloid_subject_subtype_raw_counts.csv.gz")
coldata_path <- file.path(source_root, "tables", "GSE136831_myeloid_pseudobulk_coldata.tsv")
for (p in c(counts_path, coldata_path)) if (!file.exists(p)) stop("Missing frozen input: ", p)

cell_types <- c("Macrophage", "Macrophage_Alveolar", "cMonocyte", "ncMonocyte")
diseases <- c("Control", "IPF")
minimum_cells <- 10L
expected_n <- list(
  cMonocyte = c(Control = 26L, IPF = 32L),
  ncMonocyte = c(Control = 19L, IPF = 25L),
  Macrophage = c(Control = 28L, IPF = 32L),
  Macrophage_Alveolar = c(Control = 27L, IPF = 32L)
)

coldata <- read.delim(coldata_path, check.names = FALSE, stringsAsFactors = FALSE)
required_meta <- c("sample", "subject", "cell_type", "disease", "n_cells")
if (!all(required_meta %in% names(coldata))) stop("Pseudobulk metadata fields missing")
coldata <- coldata[coldata$cell_type %in% cell_types & coldata$disease %in% diseases & coldata$n_cells >= minimum_cells, required_meta, drop = FALSE]
if (anyDuplicated(coldata$sample) || anyDuplicated(paste(coldata$subject, coldata$cell_type, sep = "__"))) stop("Unexpected duplicated subject-by-subtype library")
coldata$cell_type <- factor(coldata$cell_type, levels = cell_types)
coldata$disease <- factor(coldata$disease, levels = diseases)
observed_n <- with(coldata, table(cell_type, disease))
for (ct in names(expected_n)) {
  if (!identical(as.integer(observed_n[ct, names(expected_n[[ct]])]), as.integer(expected_n[[ct]]))) stop("Frozen library count mismatch for ", ct)
}
n_subjects_with_repeated_states <- sum(table(coldata$subject) >= 2L)
if (n_subjects_with_repeated_states < 10L) stop("Insufficient subjects with repeated subtype observations for donor-blocked models")

raw <- read.csv(gzfile(counts_path), check.names = FALSE, stringsAsFactors = FALSE)
if (!all(c("gene_id", "gene_symbol") %in% names(raw)) || anyDuplicated(raw$gene_id)) stop("Invalid frozen count identifiers")
if (!all(coldata$sample %in% names(raw))) stop("Pseudobulk count columns do not include all metadata samples")
counts <- as.matrix(raw[, coldata$sample, drop = FALSE])
storage.mode(counts) <- "numeric"
if (any(!is.finite(counts)) || any(counts < 0) || any(abs(counts - round(counts)) > 1e-8)) stop("Frozen pseudobulk counts are not finite non-negative integers")
rownames(counts) <- raw$gene_id
kcne1_idx <- which(raw$gene_symbol == "KCNE1")
if (length(kcne1_idx) != 1L) stop("Expected exactly one KCNE1 row")
kcne1_id <- raw$gene_id[kcne1_idx]

y <- DGEList(counts = counts)
y <- calcNormFactors(y)
library_size <- y$samples$lib.size * y$samples$norm.factors
if (any(!is.finite(library_size)) || any(library_size <= 0)) stop("Invalid effective library size")

model_data <- data.frame(
  KCNE1_count = as.numeric(counts[kcne1_id, ]),
  library_size = as.numeric(library_size),
  disease = coldata$disease,
  cell_type = coldata$cell_type,
  subject = factor(coldata$subject),
  n_cells = coldata$n_cells,
  stringsAsFactors = FALSE
)
all_pairs <- combn(cell_types, 2L, simplify = FALSE)
contrast_name <- function(pair) paste(pair[[1]], "minus", pair[[2]])
keep <- rowSums(cpm(y) > 1) >= ceiling(0.25 * ncol(y))
if (!keep[kcne1_idx]) stop("KCNE1 did not pass the frozen 25% pseudobulk expression filter")
y_voom <- y[keep, , keep.lib.sizes = FALSE]
design <- model.matrix(~ disease * cell_type, data = coldata)
v <- voom(y_voom, design = design, plot = FALSE)
corfit <- duplicateCorrelation(v, design = design, block = coldata$subject)
if (!is.finite(corfit$consensus.correlation)) stop("duplicateCorrelation returned a non-finite consensus correlation")
fit_voom <- lmFit(v, design = design, block = coldata$subject, correlation = corfit$consensus.correlation)
fit_voom <- eBayes(fit_voom)
voom_interaction_terms <- grep("^diseaseIPF:cell_type", colnames(design), value = TRUE)
if (length(voom_interaction_terms) != 3L) stop("Unexpected voom interaction coefficient set")
omnibus_all <- topTable(fit_voom, coef = voom_interaction_terms, number = Inf, sort.by = "none")
omnibus_all$gene_id <- rownames(omnibus_all)
omnibus_all$gene_symbol <- raw$gene_symbol[match(omnibus_all$gene_id, raw$gene_id)]
omnibus_kcne1 <- omnibus_all[omnibus_all$gene_id == kcne1_id, , drop = FALSE]
if (nrow(omnibus_kcne1) != 1L) stop("KCNE1 missing from voom omnibus output")
sensitivity_omnibus <- data.frame(
  engine = "limma_voom_duplicateCorrelation",
  target = "KCNE1",
  gene_id = kcne1_id,
  test = "global_disease_by_cell_type_interaction",
  statistic = omnibus_kcne1$F,
  df = NA_real_,
  p_value = omnibus_kcne1$P.Value,
  FDR_genomewide = omnibus_kcne1$adj.P.Val,
  consensus_subject_correlation = corfit$consensus.correlation,
  stringsAsFactors = FALSE
)

make_pair_contrast <- function(pair) {
  vec <- setNames(rep(0, ncol(design)), colnames(design))
  if (pair[[1]] != "Macrophage") vec[paste0("diseaseIPF:cell_type", pair[[1]])] <- 1
  if (pair[[2]] != "Macrophage") vec[paste0("diseaseIPF:cell_type", pair[[2]])] <- -1
  vec
}
contrast_matrix <- do.call(cbind, lapply(all_pairs, make_pair_contrast))
colnames(contrast_matrix) <- vapply(all_pairs, contrast_name, character(1))
fit_contrasts <- eBayes(contrasts.fit(fit_voom, contrast_matrix))
pair_idx <- match(kcne1_id, rownames(fit_contrasts$coefficients))
sensitivity_pairs <- data.frame(
  contrast = colnames(contrast_matrix),
  sensitivity_estimate_log_effect_difference = fit_contrasts$coefficients[pair_idx, ],
  sensitivity_se = fit_contrasts$stdev.unscaled[pair_idx, ] * fit_contrasts$sigma[pair_idx],
  sensitivity_statistic = fit_contrasts$t[pair_idx, ],
  sensitivity_p_value = fit_contrasts$p.value[pair_idx, ],
  stringsAsFactors = FALSE
)
sensitivity_pairs$sensitivity_BH_across_six_secondary_contrasts <- p.adjust(sensitivity_pairs$sensitivity_p_value, method = "BH")
write.table(model_data,file.path(run_dir,"tables","GSE136831_KCNE1_interaction_model_input.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
write.table(sensitivity_pairs,file.path(run_dir,"tables","voom_contrasts.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
write.table(sensitivity_omnibus,file.path(run_dir,"tables","voom_omnibus.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
write.table(omnibus_all,file.path(run_dir,"tables","voom_genomewide.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(run_dir,"environment","R_sessionInfo.txt"))
