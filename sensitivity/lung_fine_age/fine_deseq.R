suppressPackageStartupMessages({library(DESeq2);library(data.table)})
stopifnot(getRversion()=='4.4.3',packageVersion('DESeq2')=='1.46.0')
a=commandArgs(TRUE);root=normalizePath(a[1]);parent=a[2]
out=file.path(root,'results/fine_DE');dir.create(out,recursive=TRUE,showWarnings=FALSE)
md=fread(file.path(root,'inputs/fine_coldata.tsv'),data.table=FALSE,colClasses=c(subject='character'))
z=fread(cmd=paste('gzip -dc',shQuote(file.path(root,'inputs/fine_raw_pseudobulk.tsv.gz'))),data.table=FALSE);x=as.matrix(z[,-1]);rownames(x)=z[,1];storage.mode(x)='integer'
g=fread(file.path(Sys.getenv('KCNE1_LUNG_AMBIENT_RUN'),'inputs/genes.tsv'),data.table=FALSE)
all=list();diag=list()
for(cl in unique(md$cluster[md$parent==parent])){
 d=md[md$cluster==cl & md$n_cells>=10,];nc=sum(d$disease=='Control');ni=sum(d$disease=='IPF')
 base=data.frame(parent=parent,cluster=cl,label=unique(md$label[md$cluster==cl]),n_control=nc,n_IPF=ni)
 if(nc<10||ni<10){diag[[cl]]=cbind(base,status='DESCRIPTIVE_ONLY_DONOR_COVERAGE');next}
 d$disease=factor(d$disease,c('Control','IPF'));d$sex=factor(d$sex,c('Female','Male'));d$age_per10=(d$age-mean(d$age))/10;rownames(d)=d$sample
 mm=model.matrix(~age_per10+sex+disease,d);condition=kappa(cbind(1,scale(mm[,-1,drop=FALSE])),exact=TRUE)
 if(qr(mm)$rank<ncol(mm)||condition>30){diag[[cl]]=cbind(base,status='NOT_ESTIMABLE_DESIGN');next}
 cc=x[,d$sample,drop=FALSE];keep=rowSums(cc>0)>=ceiling(.25*ncol(cc));cc=cc[keep,,drop=FALSE]
 ww=character();fit=withCallingHandlers(DESeq(DESeqDataSetFromMatrix(cc,d,~age_per10+sex+disease),quiet=TRUE),warning=function(w){ww<<-c(ww,conditionMessage(w));invokeRestart('muffleWarning')})
 rr=as.data.frame(results(fit,contrast=c('disease','IPF','Control'),independentFiltering=FALSE,cooksCutoff=FALSE));rr$gene_id=rownames(rr);rr$gene_symbol=g$gene_symbol[match(rr$gene_id,g$gene_id)];rr$FDR_genomewide=p.adjust(rr$pvalue,'BH');rr$CI_low=rr$log2FoldChange-qnorm(.975)*rr$lfcSE;rr$CI_high=rr$log2FoldChange+qnorm(.975)*rr$lfcSE;rr$beta_converged=mcols(fit)$betaConv
 fwrite(rr,file.path(out,paste0(cl,'_genomewide.tsv.gz')),sep='\t')
 k=rr[rr$gene_symbol=='KCNE1',]
 diag[[cl]]=cbind(base,status=if(nrow(k)==0)'KCNE1_NOT_TESTED' else if(k$beta_converged)'PASS' else 'KCNE1_NONCONVERGED',condition_number=condition,warnings=paste(unique(ww),collapse=' | '),nonconverged_genes=sum(!rr$beta_converged,na.rm=TRUE))
 if(nrow(k))all[[cl]]=cbind(base,k,genes_tested=sum(is.finite(rr$pvalue)))
 saveRDS(list(coldata=d,genes=rownames(cc),size_factors=sizeFactors(fit),KCNE1=k),file.path(out,paste0(cl,'_model_metadata.rds')))
 cat(cl,'DONE\n');flush.console()
}
if(length(all))fwrite(rbindlist(all,fill=TRUE),file.path(out,paste0(parent,'_KCNE1.tsv')),sep='\t')
fwrite(rbindlist(diag,fill=TRUE),file.path(out,paste0(parent,'_diagnostics.tsv')),sep='\t')
writeLines(capture.output(sessionInfo()),file.path(out,paste0(parent,'_sessionInfo.txt')))
