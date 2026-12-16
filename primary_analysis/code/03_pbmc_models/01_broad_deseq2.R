#!/usr/bin/env Rscript
# Reference-only DESeq2 branch of the frozen ROUND6 analysis. NOT RUN in this finalization.
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2)
engine <- 'deseq2'; model <- args[1]; run <- args[2]
input_dir <- Sys.getenv('KCNE1_COMPACT_INPUT_DIR')
if (!nzchar(input_dir)) stop('Set KCNE1_COMPACT_INPUT_DIR; use a new output run directory.')
stopifnot(as.character(packageVersion('DESeq2'))=='1.46.0')
stopifnot(engine=='deseq2', model %in% c('unadjusted','adjusted'))
suppressPackageStartupMessages(library(DESeq2))
metadata <- fread(file.path(input_dir,'round6_pbmc_donor_metadata.tsv'))
metadata$patient_id <- as.character(metadata$patient_id)
summary_rows <- list(); family_rows <- list()
for(tag in c('classical','nonclassical')) {
  dt <- read.delim(gzfile(file.path(input_dir,paste0('round6_pbmc_counts_',tag,'.tsv.gz'))),check.names=FALSE)
  genes <- dt[[1]]; cnt <- as.matrix(dt[,-1]); rownames(cnt) <- genes
  md <- metadata[metadata$tag==tag,]; md <- md[match(colnames(cnt),md$patient_id),]
  stopifnot(identical(colnames(cnt),md$patient_id),!anyNA(md[,c('age','sex','disease_group')]))
  for(cn in c('ControlvsAllIPF','ControlvsStable','ControlvsProg')) {
    test <- switch(cn,ControlvsAllIPF='IPF',ControlvsStable='Stable_IPF',ControlvsProg='Progressive_IPF')
    groups <- if(cn=='ControlvsAllIPF') ifelse(md$disease_group=='Control','Control','IPF') else md$disease_group
    keep <- groups %in% c('Control',test)
    y <- cnt[,keep,drop=FALSE]
    col <- data.frame(g=factor(groups[keep],levels=c('Control',test)),age=md$age[keep],sex=factor(md$sex[keep],levels=c('Female','Male')),row.names=md$patient_id[keep])
    # Equivalent intercept reparameterization, keeping age continuous in years.
    # No covariate, subject, contrast, estimator or default DESeq2 setting changes.
    age_center <- if(model=='adjusted') mean(col$age) else 0
    if(model=='adjusted') col$age <- col$age-age_center
    formula <- if(model=='unadjusted') ~g else ~age+sex+g
    des <- model.matrix(formula,col)
    stopifnot(qr(des)$rank==ncol(des),nrow(des)==ncol(y),all(is.finite(des)))
    coef_id <- which(startsWith(colnames(des),'g')); stopifnot(length(coef_id)==1)
    prefix <- paste('round6_pbmc',engine,tag,cn,model,sep='_')
    warnings <- character()
    result <- withCallingHandlers({
      if(engine=='deseq2') {
        dds <- DESeqDataSetFromMatrix(round(y),col,formula)
        dds <- DESeq(dds,quiet=TRUE)
        rr <- results(dds,contrast=c('g',test,'Control'))
        r <- as.data.frame(rr); r$gene <- rownames(r)
        tt <- data.table(gene=r$gene,log2FC=r$log2FoldChange,lfcSE=r$lfcSE,stat=r$stat,CI_low=r$log2FoldChange-qnorm(.975)*r$lfcSE,CI_high=r$log2FoldChange+qnorm(.975)*r$lfcSE,baseMean=r$baseMean,pval=r$pvalue,FDR=r$padj)
        saveRDS(list(fit=dds,results=rr,design=des,donors=col,age_center=age_center),file.path(run,'evidence',paste0(prefix,'_fit.rds')),compress=TRUE)
      }
      tt
    },warning=function(w){warnings <<- c(warnings,conditionMessage(w));invokeRestart('muffleWarning')})
    result[,`:=`(contrast=cn,engine=engine,celltype=tag,model=model)]
    fwrite(result,file.path(run,'tables',paste0(prefix,'_full.tsv.gz')),sep='\t')
    kk <- result[gene=='KCNE1']; stopifnot(nrow(kk)==1,is.finite(kk$log2FC),is.finite(kk$pval))
    kk[,`:=`(n_control=sum(col$g=='Control'),n_IPF=sum(col$g==test),design_rank=qr(des)$rank)]
    summary_rows[[prefix]] <- kk
    family_rows[[prefix]] <- data.table(engine=engine,celltype=tag,contrast=cn,model=model,input_genes=nrow(result),tested_P=sum(!is.na(result$pval)),tested_FDR=sum(!is.na(result$FDR)),n_subjects=nrow(col),rank=qr(des)$rank,warnings=paste(unique(warnings),collapse=' | '))
    cat(prefix,' KCNE1 beta=',kk$log2FC,' P=',kk$pval,' FDR=',kk$FDR,'\n'); flush.console()
    rm(result,tt); gc()
  }
}
fwrite(rbindlist(summary_rows,fill=TRUE),file.path(run,'tables',paste0('round6_pbmc_',engine,'_',model,'_KCNE1.tsv')),sep='\t')
fwrite(rbindlist(family_rows,fill=TRUE),file.path(run,'tables',paste0('round6_pbmc_',engine,'_',model,'_families.tsv')),sep='\t')
capture.output(sessionInfo(),file=file.path(run,'evidence',paste0('round6_pbmc_',engine,'_',model,'_session.txt')))
