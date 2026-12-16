suppressPackageStartupMessages({library(DESeq2);library(data.table)})
stopifnot(getRversion()=='4.4.3',packageVersion('DESeq2')=='1.46.0');options(digits=17)
a=commandArgs(TRUE);root=normalizePath(a[1]);comp=a[2];variant=a[3];out=file.path(root,'results/DESeq2');dir.create(out,recursive=TRUE,showWarnings=FALSE)
readc=function(v){d=fread(file.path(root,'inputs',paste0(v,'_',comp,'.tsv.gz')),header=TRUE,check.names=FALSE);x=as.matrix(d[,-1,with=FALSE]);rownames(x)=d[[1]];x}
raw=readc('raw');x=readc(variant);md=fread(file.path(root,'inputs/pseudobulk_coldata.tsv'),colClasses=c(patient_id='character'));md=md[compartment==comp];md=md[match(colnames(x),patient_id)]
keep=if(grepl('^guided_',comp))rowSums(raw>=10)>=max(3,ceiling(.25*ncol(raw))) else rowSums(raw>0)>=9
raw=raw[keep,,drop=FALSE];x=x[keep,,drop=FALSE];y=round(x);storage.mode(y)='integer'
dat=data.frame(age=md$age_years-mean(md$age_years),sex=factor(md$sex,c('Female','Male')),disease=factor(md$disease,c('Control','IPF')),row.names=md$patient_id)
stopifnot(qr(model.matrix(~age+sex+disease,dat))$rank==4,nrow(dat)==38,sum(dat$disease=='Control')==13)
w=character();f=withCallingHandlers({dds=DESeqDataSetFromMatrix(y,dat,~age+sex+disease);dds=DESeq(dds,quiet=TRUE)
 if(comp=='all_PBMC')r=results(dds,contrast=c('disease','IPF','Control'),independentFiltering=FALSE,cooksCutoff=FALSE,alpha=.05) else if(grepl('^guided_',comp))r=results(dds,contrast=c('disease','IPF','Control'),independentFiltering=FALSE) else r=results(dds,contrast=c('disease','IPF','Control'))
 list(dds=dds,r=r)},warning=function(z){w<<-c(w,conditionMessage(z));invokeRestart('muffleWarning')})
t=as.data.frame(f$r);t$gene=rownames(t);t$BH_all_finite_P=p.adjust(t$pvalue,'BH');t$CI_low=t$log2FoldChange-qnorm(.975)*t$lfcSE;t$CI_high=t$log2FoldChange+qnorm(.975)*t$lfcSE;t$beta_converged=mcols(f$dds)$betaConv
fwrite(t,file.path(out,paste0(variant,'_',comp,'_genomewide.tsv.gz')),sep='\t')
k=t[t$gene%in%c('KCNE1','TOLLIP','RPUSD2','ZNF672','TOMM40L','PSMB1'),];k$compartment=comp;k$variant=variant;k$n_control=13;k$n_IPF=25;k$genes_input=nrow(y);k$finite_P=sum(is.finite(t$pvalue));k$rounding_max=max(abs(y-x));k$KCNE1_max_rounding=max(abs(y['KCNE1',]-x['KCNE1',]));k$warnings=paste(unique(w),collapse=' | ');k$independent_filtering=!grepl('^guided_',comp)&&comp!='all_PBMC'
fwrite(k,file.path(out,paste0(variant,'_',comp,'_selected.tsv')),sep='\t');saveRDS(f,file.path(out,paste0(variant,'_',comp,'_fit.rds')))
fwrite(data.frame(patient_id=colnames(y),raw_KCNE1=raw['KCNE1',],corrected_KCNE1=x['KCNE1',],rounded_KCNE1=y['KCNE1',],sizeFactor=sizeFactors(f$dds)),file.path(out,paste0(variant,'_',comp,'_donor.tsv')),sep='\t')
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'));cat('COMPLETE',variant,comp,'KCNE1',t['KCNE1','log2FoldChange'],t['KCNE1','padj'],'\n')
