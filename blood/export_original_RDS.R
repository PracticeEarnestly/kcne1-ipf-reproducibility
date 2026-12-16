suppressPackageStartupMessages({library(DESeq2);library(data.table)})
options(digits=17)
project=Sys.getenv('KCNE1_PROJECT_ROOT');run=Sys.getenv('KCNE1_RUN_DIR')
if(!nzchar(project)||!nzchar(run))stop('Set KCNE1_PROJECT_ROOT and KCNE1_RUN_DIR')
src=file.path(project,'historical_inputs/blood_pseudobulk/results/broad_monocytes/models/broad_monocytes_adjusted.rds')
out=file.path(run,'blood/results')
x=readRDS(src);r=as.data.frame(x$results);r$gene=rownames(r)
r$CI_low=r$log2FoldChange-qnorm(.975)*r$lfcSE;r$CI_high=r$log2FoldChange+qnorm(.975)*r$lfcSE
r$BH_all_finite_P_technical=p.adjust(r$pvalue,'BH')
r$primary_FDR_rule='DESeq2 native independent filtering; alpha=0.1; default Cooks cutoff'
fwrite(r,file.path(out,'broad_original_adjusted_full_from_RDS.tsv.gz'),sep='\t')
k=r[r$gene=='KCNE1',]
stopifnot(abs(k$padj-0.0165664470295433)<1e-15,abs(k$BH_all_finite_P_technical-0.0231376179669010)<1e-15)
audit=data.frame(gene='KCNE1',log2FC=k$log2FoldChange,P=k$pvalue,native_padj=k$padj,BH_all_finite_P_technical=k$BH_all_finite_P_technical,input_genes=nrow(r),finite_P=sum(is.finite(r$pvalue)),finite_native_padj=sum(is.finite(r$padj)),independentFiltering=TRUE,cooksCutoff='DESeq2 default',alpha=metadata(x$results)$alpha,filterThreshold=unname(metadata(x$results)$filterThreshold))
fwrite(audit,file.path(out,'broad_original_filtering_audit.tsv'),sep='\t')
cat('Exported existing fit only; 18438 rows; no refit.\n')
