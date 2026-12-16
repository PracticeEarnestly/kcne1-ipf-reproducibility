#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(DESeq2);library(data.table)})
stopifnot(getRversion()=='4.4.3',packageVersion('DESeq2')=='1.46.0',packageVersion('data.table')=='1.18.4')
options(digits=17);set.seed(20261211)
a=commandArgs(TRUE);base=normalizePath(a[1]);archive=normalizePath(a[2]);out=normalizePath(a[3]);rows=list();checks=list()
read_counts=function(p){t=fread(p,header=TRUE,check.names=FALSE);y=as.matrix(t[,-1,with=FALSE]);rownames(y)=t[[1]];storage.mode(y)='integer';y}
summary_row=function(dds,r,compartment,model,target,source,rule){
 t=as.data.frame(r);k=t['KCNE1',];stopifnot(nrow(k)==1,is.finite(k$log2FoldChange),mcols(dds)['KCNE1','betaConv'])
 data.frame(compartment=compartment,model=model,contrast=paste(target,'vs Control'),log2FC=k$log2FoldChange,SE=k$lfcSE,CI_low=k$log2FoldChange-qnorm(.975)*k$lfcSE,CI_high=k$log2FoldChange+qnorm(.975)*k$lfcSE,P=k$pvalue,Native_BH_FDR=k$padj,BH_all_finite_P=p.adjust(t$pvalue,'BH')[match('KCNE1',rownames(t))],n_control=13,n_IPF=if(target=='Stable_IPF')13 else 12,genes_input=nrow(dds),finite_P=sum(is.finite(t$pvalue)),source=source,filter_rule=rule,group_definition='Blood collected at diagnosis; IPF grouping by survival through 36 months')
}
for(tag in c('classical','nonclassical')){
 cnt=read_counts(file.path(base,paste0('round6_pbmc_counts_',tag,'.tsv.gz')));md=fread(file.path(base,'round6_pbmc_donor_metadata.tsv'),colClasses=c(patient_id='character'),data.table=FALSE);md=md[md$tag==tag,]
 for(mod in c('adjusted','unadjusted'))for(target in c('Stable_IPF','Progressive_IPF')){
 cn=if(target=='Stable_IPF')'ControlvsStable' else 'ControlvsProg';name=paste('round6_pbmc_deseq2',tag,cn,mod,sep='_');file=file.path(archive,paste0('deseq2_',mod),'evidence',paste0(name,'_fit.rds'));z=readRDS(file)
 donors=rownames(colData(z$fit));m=md[match(donors,md$patient_id),];expected=md$patient_id[md$disease_group%in%c('Control',target)]
 stopifnot(setequal(donors,expected),identical(unname(counts(z$fit)),unname(cnt[rownames(z$fit),donors])),identical(as.character(z$donors$g),m$disease_group),all(as.character(z$donors$sex)==m$sex),all(abs(z$donors$age-(m$age-if(mod=='adjusted')mean(m$age) else 0))<1e-10))
 label=paste('Original broad-class',tag,'monocytes');model=if(mod=='adjusted')'Age/sex-adjusted' else 'Disease-only'
 rr=results(z$fit,contrast=c('g',target,'Control'));stopifnot(isTRUE(all.equal(as.data.frame(rr),as.data.frame(z$results),tolerance=1e-12)))
 rows[[name]]=summary_row(z$fit,rr,label,model,target,'reused','accepted broad-class gene input; DESeq2 default independent filtering and Cook rule')
 checks[[name]]=data.frame(model=name,count_match=TRUE,donor_match=TRUE,design_match=TRUE,result_match=TRUE)
 }
}
fwrite(rbindlist(checks),file.path(out,'provenance/archive_fit_checks.tsv'),sep='\t')
sets=list(broad_monocyte_parent=list(count='broad_monocytes_parent/broad_monocytes_counts.tsv.gz',meta='broad_monocytes_parent/broad_monocytes_coldata.tsv',id='patient_id',age='age'))
for(st in c('Classical_Monocyte','Intermediate_Monocyte','Nonclassical_Monocyte'))sets[[st]]=list(count='manual_monocyte_states/manual_monocyte_state_raw_counts.tsv.gz',meta='manual_monocyte_states/manual_monocyte_state_coldata.tsv',id='sample',age='age_years',state=st)
for(name in names(sets)){
 s=sets[[name]];cnt=read_counts(file.path(base,s$count));md=fread(file.path(base,s$meta),data.table=FALSE,colClasses=c(patient_id='character'));md[[s$id]]=as.character(md[[s$id]])
 if(!is.null(s$state))md=md[md$cell_state==s$state & md$eligible_minimum_cells,]
 for(target in c('Stable_IPF','Progressive_IPF')){
 m=md[md$disease_group%in%c('Control',target),];y=cnt[,m[[s$id]],drop=FALSE];rule='accepted broad-parent input; no further gene prefilter'
 if(!is.null(s$state)){keep=rowSums(y>=10)>=max(3,ceiling(.25*ncol(y)));y=y[keep,,drop=FALSE];rule='count >=10 in >=max(3,ceiling(0.25*n)) donors; independentFiltering=FALSE; default Cook rule'}
 stopifnot(sum(m$disease_group=='Control')==13,sum(m$disease_group==target)==if(target=='Stable_IPF')13 else 12)
 dat=data.frame(group=factor(m$disease_group,c('Control',target)),age=m[[s$age]]-mean(m[[s$age]]),sex=factor(m$sex,c('Female','Male')),row.names=m[[s$id]])
 for(mod in c('Age/sex-adjusted','Disease-only')){
 form=if(mod=='Age/sex-adjusted')~age+sex+group else ~group;stopifnot(qr(model.matrix(form,dat))$rank==ncol(model.matrix(form,dat)))
 key=paste(name,target,if(mod=='Age/sex-adjusted')'adjusted' else 'unadjusted',sep='_');cat('Fitting',key,nrow(y),'genes\n');flush.console();w=character()
 fit=withCallingHandlers({dds=DESeqDataSetFromMatrix(y,dat,form);dds=DESeq(dds,quiet=TRUE);r=if(is.null(s$state))results(dds,contrast=c('group',target,'Control')) else results(dds,contrast=c('group',target,'Control'),independentFiltering=FALSE);list(dds=dds,r=r)},warning=function(z){w<<-c(w,conditionMessage(z));invokeRestart('muffleWarning')})
 saveRDS(fit,file.path(out,'models',paste0(key,'.rds')))
 tt=as.data.table(as.data.frame(fit$r),keep.rownames='gene');tt[,BH_all_finite_P:=p.adjust(pvalue,'BH')];fwrite(tt,file.path(out,'results',paste0(key,'_genomewide.tsv.gz')),sep='\t')
 label=if(name=='broad_monocyte_parent')'Broad monocyte parent' else paste('Marker-guided',tolower(sub('_Monocyte','',name)),'monocytes')
 rows[[key]]=summary_row(fit$dds,fit$r,label,mod,target,'fitted',rule);rows[[key]]$warnings=paste(unique(w),collapse=' | ')
 fwrite(rbindlist(rows,fill=TRUE),file.path(out,'results/KCNE1_outcome_vs_control.tsv'),sep='\t')
 }
 }
}
stopifnot(length(rows)==24);capture.output(sessionInfo(),file=file.path(out,'provenance/R_outcome_session.txt'));cat('COMPLETE\n')
