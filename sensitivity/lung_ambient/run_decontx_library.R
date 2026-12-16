suppressPackageStartupMessages({library(Matrix);library(celda);library(data.table)})
args=commandArgs(trailingOnly=TRUE);stopifnot(length(args)==3)
root=normalizePath(args[1]);lib=args[2];scheme=args[3]
stopifnot(scheme %in% c('author','merged'))
out=file.path(root,'decontx',scheme,lib);dir.create(out,recursive=TRUE,showWarnings=FALSE)
if(file.exists(file.path(out,'COMPLETE.txt')))quit(status=0)
md=fread(file.path(root,'inputs/libraries',paste0(lib,'.tsv')),colClasses=c(subject='character',Library_Identity='character'),data.table=FALSE)
genes=fread(file.path(root,'inputs/genes.tsv'),data.table=FALSE)
con=gzfile(file.path(root,'inputs/libraries',paste0(lib,'.mtx.gz')));raw=as(readMM(con),'CsparseMatrix')
rownames(raw)=genes$gene_id;colnames(raw)=md$CellBarcode_Identity
stopifnot(ncol(raw)==nrow(md),all(colSums(raw)>0),all(raw@x>=0))
z=md$Manuscript_Identity
if(scheme=='merged'){
 z[z %in% c('cMonocyte','ncMonocyte')]='Monocytes_merged'
 z[z %in% c('Macrophage','Macrophage_Alveolar')]='Macrophages_merged'
}
seed=fread(file.path(root,'inputs/libraries.tsv'))[library==lib,seed]
warning_log=character();parameters=list(x=raw,z=as.integer(factor(z)),seed=seed,verbose=TRUE)
if('embedding' %in% names(formals(celda::decontX)))parameters$embedding=FALSE
fit=withCallingHandlers(do.call(celda::decontX,parameters),warning=function(w){warning_log<<-c(warning_log,conditionMessage(w));invokeRestart('muffleWarning')})
stopifnot(is.list(fit),!is.null(fit$decontXcounts),!is.null(fit$contamination))
corrected=fit$decontXcounts
stopifnot(identical(dim(corrected),dim(raw)),all(is.finite(corrected@x)),all(corrected@x>=0),all(fit$contamination>=0 & fit$contamination<=1))
stopifnot(max(colSums(corrected)-colSums(raw))<1e-6)
saveRDS(fit,file.path(out,'decontx_fit.rds'),compress='gzip')
kc=which(genes$gene_symbol=='KCNE1');stopifnot(length(kc)==1)
qc=data.frame(barcode=md$CellBarcode_Identity,library=lib,subject=md$subject,disease=md$disease,parent=md$parent,subclass=md$Subclass_Cell_Identity,core=md$core,subgroup=md$subgroup,contamination=fit$contamination,raw_total=colSums(raw),corrected_total=colSums(corrected),raw_KCNE1=as.numeric(raw[kc,]),corrected_KCNE1=as.numeric(corrected[kc,]))
fwrite(qc,file.path(out,'cell_qc.tsv.gz'),sep='\t')
states=c('cMonocyte','ncMonocyte','Macrophage','Macrophage_Alveolar')
focal=md$parent %in% states
samples=sort(unique(paste(md$subject[focal],md$parent[focal],sep='__')))
pb=list()
for(subset in c('parent','core')){
 v=rep(1,sum(focal));if(subset=='core')v=as.numeric(md$core[focal])
 membership=sparseMatrix(i=which(focal),j=match(paste(md$subject[focal],md$parent[focal],sep='__'),samples),x=v,dims=c(nrow(md),length(samples)))
 pb[[subset]]=as.matrix(corrected %*% membership);colnames(pb[[subset]])=samples
}
saveRDS(pb,file.path(out,'pseudobulk.rds'))
markers=c('KCNE1','SFTPC','SFTPA1','SFTPB','EPCAM','KRT19','COL1A1','DCN','PECAM1','VWF','CD3D','MS4A1','LYZ','LST1','FCN1','S100A8','FCGR3A','PPARG','FABP4','MARCO','MKI67','TOP2A')
summ=list();k=0
for(g in markers){
 ii=which(genes$gene_symbol==g);if(length(ii)!=1)next
 for(p in unique(md$parent)){
  ix=md$parent==p;a=as.numeric(raw[ii,ix]);b=as.numeric(corrected[ii,ix]);k=k+1
  summ[[k]]=data.frame(library=lib,subject=md$subject[1],disease=md$disease[1],parent=p,gene=g,cells=sum(ix),raw_total=sum(a),corrected_total=sum(b),raw_positive=sum(a>0),corrected_positive=sum(b>0),corrected_ge1=sum(b>=1))
 }
}
fwrite(rbindlist(summ),file.path(out,'marker_qc.tsv'),sep='\t')
writeLines(capture.output(str(fit,max.level=2)),file.path(out,'fit_structure.txt'))
writeLines(unique(warning_log),file.path(out,'warnings.txt'))
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
writeLines('Completed; final convergence must be checked from stored fit estimates/loglik.',file.path(out,'COMPLETE.txt'))
cat('COMPLETED',lib,scheme,'median contamination',median(fit$contamination),'\n')
