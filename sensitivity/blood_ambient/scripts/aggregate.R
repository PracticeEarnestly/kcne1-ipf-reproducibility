suppressPackageStartupMessages({library(Matrix);library(data.table)})
root=normalizePath(commandArgs(TRUE)[1]);libs=fread(file.path(root,'inputs/libraries.tsv'),colClasses=c(patient_id='character'));genes=fread(file.path(root,'inputs/genes.tsv'))$gene
md=fread(file.path(root,'inputs/pseudobulk_coldata.tsv'),colClasses=c(patient_id='character'));diagnostics=list()
for(scheme in c('broad','merged')){
 mats=lapply(unique(md$compartment),function(s){d=md[compartment==s];matrix(0,length(genes),nrow(d),dimnames=list(genes,d$patient_id))});names(mats)=unique(md$compartment)
 for(i in seq_len(nrow(libs))){
  lib=libs$library[i];id=libs$patient_id[i];out=file.path(root,'decontx',scheme,lib);stopifnot(file.exists(file.path(out,'COMPLETE.txt')))
  fit=readRDS(file.path(out,'fit.rds'));pb=readRDS(file.path(out,'pseudobulk.rds'));est=fit$estimates[[1]]
  lines=readLines(file.path(root,'logs',paste0('decontx_',scheme,'_',lib,'.log')),warn=FALSE);ll=lines[grepl('converge:',lines,fixed=TRUE)];cv=as.numeric(sub('.*converge: *','',tail(ll,1)));stopifnot(length(cv)==1,is.finite(cv))
  z=table(fit$runParams$z,fit$z);stopifnot(all(rowSums(z>0)==1),all(colSums(z>0)==1))
  diagnostics[[length(diagnostics)+1]]=data.frame(scheme=scheme,library=lib,iteration=est$iteration,convergence=cv,threshold=fit$runParams$convergence,converged=cv<fit$runParams$convergence,median_contamination=median(fit$contamination),logLik_final=tail(est$logLikelihood,1),warnings=paste(readLines(file.path(out,'warnings.txt')),collapse=' | '))
  for(s in names(mats))if(id%in%colnames(mats[[s]]))mats[[s]][,id]=pb[,s]
  rm(fit);gc(verbose=FALSE)
 }
 for(s in names(mats)){raw=fread(cmd=paste('gzip -dc',shQuote(file.path(root,'inputs',paste0('raw_',s,'.tsv.gz')))),header=TRUE);stopifnot(identical(raw[[1]],genes));x=mats[[s]];stopifnot(max(x-as.matrix(raw[,-1,with=FALSE]))<1e-6);fwrite(data.table(gene=genes,x),file.path(root,'inputs',paste0('decontx_',scheme,'_',s,'.tsv.gz')),sep='\t')}
}
d=rbindlist(diagnostics);fwrite(d,file.path(root,'qa/decontx_diagnostics.tsv'),sep='\t');stopifnot(nrow(d)==76,all(d$converged));cat('76 fits pass convergence. Aggregation complete.\n')
