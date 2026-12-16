suppressPackageStartupMessages({library(DESeq2);library(data.table)})
args=commandArgs(trailingOnly=TRUE);stopifnot(length(args)==2)
root=normalizePath(args[1]);repro=normalizePath(args[2]);out=file.path(root,'results')
counts=fread(file.path(repro,'data/processed/lung/objects/GSE136831_myeloid_subject_subtype_raw_counts.csv.gz'))
md=fread(file.path(root,'inputs/coldata_demographic.tsv'),data.table=FALSE,colClasses=c(subject='character',sample='character'))
gene_id=counts$gene_id;symbol=counts$gene_symbol;x=as.matrix(counts[,-c('gene_id','gene_symbol'),with=FALSE]);storage.mode(x)='integer';rownames(x)=gene_id
stopifnot(identical(colnames(x),md$sample),!anyNA(md[,c('age','sex','disease')]))
writeLines(capture.output(sessionInfo()),file.path(root,'qa/DESeq2_sessionInfo.txt'))
ans=list();diag=list();k=0L
for(state in c('cMonocyte','ncMonocyte','Macrophage','Macrophage_Alveolar')){
 d=md[md$cell_type==state,];rownames(d)=d$sample;d$disease=factor(d$disease,levels=c('Control','IPF'));d$sex=factor(d$sex,levels=c('Female','Male'));d$age_centered=d$age-mean(d$age)
 cc=x[,d$sample,drop=FALSE];keep=rowSums(cc>0)>=ceiling(.25*ncol(cc));cc=cc[keep,,drop=FALSE]
 for(model in c('matched_unadjusted','age_sex_adjusted')){
  formula=if(model=='age_sex_adjusted')~age_centered+sex+disease else ~disease
  design=model.matrix(formula,d);stopifnot(qr(design)$rank==ncol(design))
  cat('Fitting',state,model,nrow(cc),'genes',nrow(d),'donors\n');flush.console()
  warn=character();fit_path=file.path(out,paste0(state,'_',model,'_DESeqDataSet.rds'));fit=if(file.exists(fit_path))readRDS(fit_path) else withCallingHandlers(DESeq(DESeqDataSetFromMatrix(cc,d,formula),quiet=TRUE),warning=function(w){warn<<-c(warn,conditionMessage(w));invokeRestart('muffleWarning')});if(!file.exists(fit_path))saveRDS(fit,fit_path)
  rr=as.data.frame(results(fit,contrast=c('disease','IPF','Control'),independentFiltering=FALSE,cooksCutoff=FALSE))
  native=results(fit,contrast=c('disease','IPF','Control'));rr$P_native_default=native$pvalue;rr$FDR_native_default=native$padj;rr$native_independent_filter_threshold=unname(metadata(native)$filterThreshold);rr$native_alpha=0.1;rr$native_nonNA_adjusted_P=sum(is.finite(native$padj));rr$maxCooks=mcols(fit)$maxCooks
  rr$gene_id=rownames(rr);rr$gene_symbol=symbol[match(rr$gene_id,gene_id)];rr$FDR_genomewide=NA_real_;ok=is.finite(rr$pvalue);rr$FDR_genomewide[ok]=p.adjust(rr$pvalue[ok],method='BH');rr$CI_low=rr$log2FoldChange-1.96*rr$lfcSE;rr$CI_high=rr$log2FoldChange+1.96*rr$lfcSE
  rr$cell_type=state;rr$model=model;rr$beta_converged=mcols(fit)$betaConv;rr$n_control=sum(d$disease=='Control');rr$n_IPF=sum(d$disease=='IPF');rr$n_genes_tested=sum(ok)
  fwrite(rr,file.path(out,paste0(state,'_',model,'_genomewide.tsv.gz')),sep='\t')
  k=k+1;ans[[k]]=rr[rr$gene_symbol=='KCNE1',];diag[[k]]=data.frame(cell_type=state,model=model,genes_retained=nrow(cc),genes_finite_P=sum(ok),nonconverged=sum(!mcols(fit)$betaConv),KCNE1_converged=ans[[k]]$beta_converged,n_control=sum(d$disease=='Control'),n_IPF=sum(d$disease=='IPF'),design_rank=qr(design)$rank,design_columns=ncol(design),warnings=paste(unique(warn),collapse=' | '))
  saveRDS(list(formula=formula,coldata=d,sizeFactors=sizeFactors(fit),dispersion_function=dispersionFunction(fit),native_results_metadata=metadata(native),KCNE1=ans[[k]]),file.path(out,paste0(state,'_',model,'_fit_metadata.rds')))
  fwrite(rbindlist(ans),file.path(out,'KCNE1_within_state_DESeq2.tsv'),sep='\t');fwrite(rbindlist(diag),file.path(root,'qa/DESeq2_diagnostics.tsv'),sep='\t')
 }
}
a=rbindlist(ans);a[,FDR_KCNE1_four_states:=p.adjust(pvalue,'BH'),by=model];fwrite(a,file.path(out,'KCNE1_within_state_DESeq2.tsv'),sep='\t')
old=fread(file.path(repro,'results/tables/Supplementary_Table_S4_lung_DESeq2.tsv'))
cmp=merge(a[model=='matched_unadjusted'],old,by='cell_type');cmp[,effect_difference:=log2FoldChange-DESeq2_log2FC_IPF_minus_Control];cmp[,FDR_difference:=FDR_genomewide-DESeq2_FDR_genomewide];fwrite(cmp,file.path(root,'qa/unadjusted_vs_frozen.tsv'),sep='\t')
stopifnot(all(a$beta_converged),max(abs(cmp$effect_difference))<0.005)
cat('COMPLETE\n');print(a[,.(cell_type,model,log2FoldChange,CI_low,CI_high,pvalue,FDR_genomewide)])
