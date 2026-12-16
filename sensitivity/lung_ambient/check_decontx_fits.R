suppressPackageStartupMessages({library(celda);library(data.table)})
root=normalizePath(commandArgs(trailingOnly=TRUE)[1]);libs=fread(file.path(root,'inputs/libraries.tsv'))$library
rows=list();i=0
for(scheme in c('author','merged'))for(lib in libs){
 path=file.path(root,'decontx',scheme,lib)
 if(!file.exists(file.path(path,'COMPLETE.txt')))stop('Incomplete library: ',scheme,' ',lib)
 fit=readRDS(file.path(path,'decontx_fit.rds'));est=fit$estimates[[1]]
 tab=table(fit$runParams$z,fit$z)
 partitions_ok=all(rowSums(tab>0)==1)&all(colSums(tab>0)==1)
 q=fread(cmd=paste('gzip -dc',shQuote(file.path(path,'cell_qc.tsv.gz'))))
 genes=fread(file.path(root,'inputs/genes.tsv'))
 stopifnot(identical(rownames(fit$decontXcounts),genes$gene_id),identical(colnames(fit$decontXcounts),q$barcode),all(q$corrected_KCNE1<=q$raw_KCNE1+1e-8))
 logpath=file.path(root,'logs',paste0('decontx_',scheme,'_',lib,'.log'))
 log=readLines(logpath,warn=FALSE);iterations=log[grepl('converge:',log,fixed=TRUE)]
 convergence=if(length(iterations))as.numeric(sub('.*converge: *','',tail(iterations,1))) else NA_real_
 # Resumed pilot log may contain no iterations; the retained pilot log is authoritative.
 if(!is.finite(convergence) && file.exists(file.path(root,'qa/pilot_observed_convergence.tsv'))){
  obs=fread(file.path(root,'qa/pilot_observed_convergence.tsv'))
  v=obs[obs$library==lib & obs$scheme==scheme,]
  if(nrow(v)==1){stopifnot(est$iteration==v$iteration);convergence=v$reported_convergence}
 }
 i=i+1
 rows[[i]]=data.frame(scheme=scheme,library=lib,cells=nrow(q),n_labels=nrow(tab),labels_preserved=partitions_ok,iteration=est$iteration,maxIter=fit$runParams$maxIter,reported_convergence=convergence,threshold=fit$runParams$convergence,converged=is.finite(convergence)&&convergence<fit$runParams$convergence,median_contamination=median(q$contamination),q95_contamination=quantile(q$contamination,.95),raw_UMI=sum(q$raw_total),corrected_UMI=sum(q$corrected_total),logLik_final=tail(est$logLikelihood,1),warnings=paste(readLines(file.path(path,'warnings.txt'),warn=FALSE),collapse=' | '))
 rm(fit);gc(verbose=FALSE)
}
a=rbindlist(rows);fwrite(a,file.path(root,'qa/decontx_diagnostics.tsv'),sep='\t')
stopifnot(nrow(a)==166,all(a$labels_preserved),all(a$corrected_UMI<=a$raw_UMI+1e-5))
if(!all(a$converged))stop('Final convergence incomplete; inspect decontx_diagnostics.tsv before inference.')
cat('All 166 library fits pass convergence and label-partition checks\n')
