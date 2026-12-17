if(nzchar(Sys.getenv('KCNE1_VOOM_R_LIBS'))) .libPaths(c(Sys.getenv('KCNE1_VOOM_R_LIBS'),.libPaths()))
suppressPackageStartupMessages({library(edgeR);library(limma);library(data.table)})
stopifnot(getRversion()=='4.1.3',packageVersion('limma')=='3.50.3')
a=commandArgs(TRUE);root=normalizePath(a[1]);parent=a[2];out=file.path(root,'results/fine_voom');dir.create(out,recursive=TRUE,showWarnings=FALSE)
src=file.path(Sys.getenv('KCNE1_LUNG_AMBIENT_RUN'),'inputs');g=fread(file.path(src,'genes.tsv'),data.table=FALSE)
loadtab=function(p){z=fread(cmd=paste('gzip -dc',shQuote(p)),data.table=FALSE);x=as.matrix(z[,-1]);rownames(x)=z[,1];x}
raw=loadtab(file.path(root,'inputs/fine_raw_pseudobulk.tsv.gz'));corrected=readRDS(file.path(root,'inputs/fine_decontx_pseudobulk.rds'));stopifnot(identical(dimnames(raw),dimnames(corrected)),all(corrected<=raw+1e-6))
md=fread(file.path(root,'inputs/fine_coldata.tsv'),data.table=FALSE,colClasses=c(subject='character'));pc=fread(file.path(root,'inputs/biological_composition_PCs.tsv'),data.table=FALSE,colClasses=c(subject='character'))
all=list();diagnostics=list()
fitflow=function(x,ref,d,form,label,variant){
 d$disease=factor(d$disease,c('Control','IPF'));d$sex=factor(d$sex,c('Female','Male'));d$age_per10=(d$age-mean(d$age))/10
 mm=model.matrix(form,d);condition=kappa(cbind(1,scale(mm[,-1,drop=FALSE])),exact=TRUE);stopifnot(qr(mm)$rank==ncol(mm),condition<30)
 keep=rowSums(ref>0)>=ceiling(.25*ncol(ref));cc=x[keep,,drop=FALSE];ww=character()
 fit=withCallingHandlers({v=voom(calcNormFactors(DGEList(counts=cc),method='TMM'),mm,plot=FALSE);eBayes(lmFit(v,mm))},warning=function(w){ww<<-c(ww,conditionMessage(w));invokeRestart('muffleWarning')})
 j=which(colnames(mm)=='diseaseIPF');b=fit$coefficients[,j];se=fit$stdev.unscaled[,j]*sqrt(fit$s2.post);crit=qt(.975,fit$df.total);p=fit$p.value[,j];p[rowSums(cc)==0]=NA_real_
 rr=data.frame(gene_id=rownames(cc),log2FC=b,SE=se,CI_low=b-crit*se,CI_high=b+crit*se,P=p,FDR_genomewide=p.adjust(p,'BH'));rr$gene_symbol=g$gene_symbol[match(rr$gene_id,g$gene_id)]
 fwrite(rr,file.path(out,paste0(label,'_',variant,'_genomewide.tsv.gz')),sep='\t')
 k=rr[rr$gene_symbol=='KCNE1',];if(nrow(k)){k$parent=parent;k$state=label;k$variant=variant;k$n_control=sum(d$disease=='Control');k$n_IPF=sum(d$disease=='IPF');all[[length(all)+1]]<<-k}
 diagnostics[[length(diagnostics)+1]]<<-data.frame(parent=parent,state=label,variant=variant,condition_number=condition,warnings=paste(unique(ww),collapse=' | '),genes_tested=sum(is.finite(p)))
}
for(cl in unique(md$cluster[md$parent==parent])){
 d=md[md$cluster==cl & md$n_cells>=10,];if(sum(d$disease=='Control')<10||sum(d$disease=='IPF')<10)next
 for(variant in c('raw','decontx')){x=if(variant=='raw')raw else corrected;fitflow(x[,d$sample,drop=FALSE],raw[,d$sample,drop=FALSE],d,~age_per10+sex+disease,cl,variant)}
 cat(cl,'COMPLETE\n');flush.console()
}
# Parent-level joint sensitivity: same frozen fine-state composition PCs and donors
# applied to raw versus decontaminated fractional counts with the same voom engine.
mdp=fread(file.path(src,'pseudobulk_coldata.tsv'),data.table=FALSE,colClasses=c(subject='character'));mdp=merge(mdp,pc,by=c('subject','cell_type'));d=mdp[mdp$cell_type==parent & mdp$n_cells>=10,]
cols=grep('^composition_PC',names(d),value=TRUE);cols=cols[vapply(d[,cols,drop=FALSE],function(z)all(is.finite(z)),logical(1))];form=reformulate(c('age_per10','sex',cols,'disease'))
pr=loadtab(file.path(src,'raw_parent_pseudobulk.tsv.gz'));pcor=loadtab(file.path(src,'decontx_author_parent_pseudobulk.tsv.gz'))
for(variant in c('raw','decontx')){x=if(variant=='raw')pr else pcor;fitflow(x[,d$sample,drop=FALSE],pr[,d$sample,drop=FALSE],d,form,paste0(parent,'_composition_adjusted'),variant)}
if(length(all))fwrite(rbindlist(all,fill=TRUE),file.path(out,paste0(parent,'_KCNE1.tsv')),sep='\t')
fwrite(rbindlist(diagnostics,fill=TRUE),file.path(out,paste0(parent,'_diagnostics.tsv')),sep='\t');writeLines(capture.output(sessionInfo()),file.path(out,paste0(parent,'_sessionInfo.txt')))
