suppressPackageStartupMessages({library(celda);library(Matrix);library(data.table)})
a=commandArgs(TRUE);root=normalizePath(a[1]);lib=a[2];scheme=a[3];stopifnot(scheme%in%c('broad','merged'),packageVersion('celda')=='1.22.0')
out=file.path(root,'decontx',scheme,lib);dir.create(out,recursive=TRUE,showWarnings=FALSE)
md=fread(file.path(root,'inputs/libraries',paste0(lib,'.tsv')),colClasses=c(patient_id='character'),data.table=FALSE)
genes=fread(file.path(root,'inputs/genes.tsv'))$gene
con=gzfile(file.path(root,'inputs/libraries',paste0(lib,'.mtx.gz')));x=as(readMM(con),'CsparseMatrix');rownames(x)=genes;colnames(x)=md$barcode
stopifnot(ncol(x)==nrow(md),all(colSums(x)>0));seed=fread(file.path(root,'inputs/libraries.tsv'))[library==lib,seed]
w=character();fit=withCallingHandlers(celda::decontX(x,z=as.integer(factor(md[[paste0('label_',scheme)]])),seed=seed,verbose=TRUE,estimateDelta=TRUE),warning=function(z){w<<-c(w,conditionMessage(z));invokeRestart('muffleWarning')})
y=fit$decontXcounts
stopifnot(identical(dimnames(y),dimnames(x)),all(is.finite(y@x)),all(y@x>=0),max(y-x)<1e-7)
saveRDS(fit,file.path(out,'fit.rds'),compress='gzip')
selectors=list(all_PBMC=rep(TRUE,nrow(md)),broad_monocytes=md$broad_parent,broad_classical=md$cell_type=='Classical_Monocyte',broad_nonclassical=md$cell_type=='NonClassical_Monocyte')
for(s in c('Classical_Monocyte','Intermediate_Monocyte','Nonclassical_Monocyte'))selectors[[paste0('guided_',s)]]=md$broad_parent & md$annotation==s
pseudobulk=sapply(selectors,function(ix)rowSums(y[,ix,drop=FALSE]));rownames(pseudobulk)=genes;saveRDS(pseudobulk,file.path(out,'pseudobulk.rds'))
k=match('KCNE1',genes)
qc=data.frame(md,contamination=fit$contamination,raw_total=colSums(x),corrected_total=colSums(y),raw_KCNE1=as.numeric(x[k,]),corrected_KCNE1=as.numeric(y[k,]))
fwrite(qc,file.path(out,'cell_qc.tsv.gz'),sep='\t')
markers=intersect(c('KCNE1','TOLLIP','RPUSD2','ZNF672','TOMM40L','CD14','LYZ','LST1','FCN1','S100A8','S100A9','FCGR3A','MS4A7','CD3D','CD3E','NKG7','GNLY','MS4A1','CD79A','PPBP','PF4','HBB','HBA1','FCER1A','CD1C','CLEC4C'),genes)
rows=list()
for(label in unique(md$annotation))for(g in markers){
 ix=md$annotation==label;raw=as.numeric(x[g,ix]);corrected=as.numeric(y[g,ix])
 rows[[length(rows)+1]]=data.frame(library=lib,patient_id=md$patient_id[1],disease=md$disease[1],annotation=label,gene=g,n_cells=sum(ix),raw_total=sum(raw),corrected_total=sum(corrected),raw_positive=sum(raw>0),corrected_positive=sum(corrected>0),corrected_ge1=sum(corrected>=1))
}
fwrite(rbindlist(rows),file.path(out,'marker_qc.tsv'),sep='\t');writeLines(unique(w),file.path(out,'warnings.txt'));writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
writeLines('Fit returned; convergence verified separately.',file.path(out,'COMPLETE.txt'));cat('DONE',scheme,lib,'\n')
