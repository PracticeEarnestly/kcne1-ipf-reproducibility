#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(DESeq2);library(data.table)})
stopifnot(getRversion()=="4.4.3",as.character(packageVersion("DESeq2"))=="1.46.0")
options(digits=17);set.seed(20261211)
args=commandArgs(trailingOnly=TRUE)
if(length(args)!=2) stop('Usage: Rscript models.R OUTPUT_BLOOD_DIR PROCESSED_INPUT_DIR')
out=normalizePath(args[1]);base=normalizePath(args[2])
read_counts=function(p){d=fread(p,header=TRUE,check.names=FALSE);x=as.matrix(d[,-1,with=FALSE]);rownames(x)=d[[1]];storage.mode(x)='integer';x}
extract=function(dds,res,model,omit=NA_character_){r=as.data.frame(res);k=r['KCNE1',];k$gene='KCNE1';k$model=model;k$omitted_donor=omit;k$CI_low=k$log2FoldChange-qnorm(.975)*k$lfcSE;k$CI_high=k$log2FoldChange+qnorm(.975)*k$lfcSE;k$genomewide_BH_all_finite_P=p.adjust(r$pvalue,'BH')['KCNE1'];k$genomewide_BH_all_finite_P=p.adjust(r$pvalue,'BH')[which(rownames(r)=='KCNE1')];k$beta_converged=mcols(dds)['KCNE1','betaConv'];k$n_donors=ncol(dds);k$genes=nrow(dds);k}
fit=function(count,md,design,label,native=FALSE,omit=NA_character_,save=FALSE){
 warnings=character();t=system.time({
 fit=withCallingHandlers({dds=DESeqDataSetFromMatrix(count,md,design);dds=DESeq(dds,quiet=TRUE);r=if(native)results(dds,contrast=c('disease','IPF','Control')) else results(dds,contrast=c('disease','IPF','Control'),independentFiltering=FALSE,cooksCutoff=FALSE,alpha=.05);list(dds=dds,r=r)},warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')})
 });row=extract(fit$dds,fit$r,label,omit);row$warnings=paste(unique(warnings),collapse=' | ');row$seconds=t['elapsed']
 if(save){tab=as.data.frame(fit$r);tab$gene=rownames(tab);fwrite(tab,file.path(out,'results',paste0(label,'_genomewide.tsv.gz')),sep='\t');saveRDS(fit$dds,file.path(out,'models',paste0(label,'.rds')))}
 list(row=row,dds=if(save)fit$dds else NULL)
}
all=read_counts(file.path(base,'all_pbmc/all_PBMC_donor_raw_counts.tsv.gz'))
md=fread(file.path(out,'results/composition_coldata.tsv'),data.table=FALSE,colClasses=c(patient_id='character'));rownames(md)=md$patient_id;md=md[colnames(all),];stopifnot(identical(rownames(md),colnames(all)))
md$age=md$age_years-mean(md$age_years);md$sex=factor(md$sex,levels=c('Female','Male'));md$disease=factor(md$disease,levels=c('Control','IPF'));md$mono_fraction_centered=md$monocyte_fraction-mean(md$monocyte_fraction)
all=all[rowSums(all>0)>=9,,drop=FALSE]
forms=list(all_pbmc_primary=~age+sex+disease,all_pbmc_composition=~age+sex+mono_fraction_centered+disease)
rows=list();qa=list()
for(n in names(forms)){
 x=model.matrix(forms[[n]],md);stopifnot(qr(x)$rank==ncol(x));cat(Sys.time(),n,'start\n');flush.console()
 z=fit(all,md,forms[[n]],n,save=TRUE);rows[[n]]=z$row;qa[[n]]=data.frame(model=n,rank=qr(x)$rank,columns=ncol(x),condition_number=kappa(x));cat(n,z$row$log2FoldChange,z$row$pvalue,'\n');flush.console()
}
fwrite(rbindlist(rows),file.path(out,'results/all_pbmc_composition_KCNE1.tsv'),sep='\t');fwrite(rbindlist(qa),file.path(out,'results/composition_design_QA.tsv'),sep='\t')
frozen=fread(file.path(base,'all_pbmc/all_PBMC_DESeq2_age_sex_adjusted_genomewide.tsv.gz'));frozen=frozen[gene_symbol=='KCNE1'];stopifnot(abs(rows[[1]]$log2FoldChange-frozen$log2FoldChange)<1e-7)
broad=read_counts(file.path(base,'broad_monocytes_parent/broad_monocytes_counts.tsv.gz'));bm=fread(file.path(base,'broad_monocytes_parent/broad_monocytes_coldata.tsv'),data.table=FALSE,colClasses=c(patient_id='character'));rownames(bm)=bm$patient_id;bm=bm[colnames(broad),]
bm$age=bm$age-mean(bm$age);bm$sex=factor(bm$sex,levels=c('Female','Male'));bm$disease=factor(ifelse(bm$disease_group=='Control','Control','IPF'),levels=c('Control','IPF'))
cat('broad baseline start\n');flush.console();b=fit(broad,bm,~age+sex+disease,'broad_primary',native=TRUE,save=TRUE)
ref=fread(file.path(base,'broad_monocytes_parent/KCNE1_broad_monocytes_models.tsv'))[model=='adjusted'];stopifnot(abs(b$row$log2FoldChange-ref$log2FC)<1e-7,abs(b$row$padj-ref$FDR)<1e-7)
gene4=c('KCNE1','TOLLIP','RPUSD2','ZNF672');stopifnot(all(gene4%in%rownames(broad)))
normalized=t(log2(counts(b$dds,normalized=TRUE)[gene4,,drop=FALSE]+1));norm=cbind(data.frame(patient_id=rownames(normalized),age=bm$age+mean(fread(file.path(base,'broad_monocytes_parent/broad_monocytes_coldata.tsv'))$age),sex=bm$sex,disease=bm$disease),as.data.frame(normalized));fwrite(norm,file.path(out,'results/four_gene_normalized_donor_expression.tsv'),sep='\t')
loo=function(id){take=rownames(bm)!=id;m=bm[take,,drop=FALSE];m$age=m$age-mean(m$age);cat('LOO',id,'\n');flush.console();fit(broad[,take,drop=FALSE],m,~age+sex+disease,'broad_leave_one_donor_out',native=TRUE,omit=id)$row}
res=parallel::mclapply(rownames(bm),loo,mc.cores=4L,mc.preschedule=FALSE)
stopifnot(!any(vapply(res,inherits,logical(1),'try-error')))
fwrite(rbindlist(c(list(b$row),res),fill=TRUE),file.path(out,'results/broad_monocyte_leave_one_donor_out.tsv'),sep='\t')
capture.output(sessionInfo(),file=file.path(out,'provenance/R_session.txt'))
cat('DONE all blood DESeq2 fits\n')
