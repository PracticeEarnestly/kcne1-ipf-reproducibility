if(nzchar(Sys.getenv('KCNE1_VOOM_R_LIBS'))) .libPaths(c(Sys.getenv('KCNE1_VOOM_R_LIBS'),.libPaths()))
suppressPackageStartupMessages({library(Matrix);library(data.table)})
a=commandArgs(TRUE);root=normalizePath(a[1]);src=Sys.getenv('KCNE1_LUNG_AMBIENT_RUN')
lab=fread(file.path(root,'inputs/fine_cell_labels.tsv'),data.table=FALSE,colClasses=c(subject='character'))
md=fread(file.path(root,'inputs/fine_coldata.tsv'),data.table=FALSE,colClasses=c(subject='character'));genes=fread(file.path(src,'inputs/genes.tsv'),data.table=FALSE)
pb=matrix(0,nrow=nrow(genes),ncol=nrow(md),dimnames=list(genes$gene_id,md$sample))
for(lib in unique(lab$Library_Identity)){
 fit=readRDS(file.path(src,'decontx/author',lib,'decontx_fit.rds'));x=fit$decontXcounts
 d=lab[lab$Library_Identity==lib,];ii=match(d$barcode,colnames(x));jj=match(d$sample,md$sample)
 stopifnot(!anyNA(ii),!anyNA(jj),identical(rownames(x),genes$gene_id))
 # Limit multiplication to this library's actual state columns.
 ss=unique(jj);G=sparseMatrix(i=seq_len(nrow(d)),j=match(jj,ss),x=1,dims=c(nrow(d),length(ss)))
 pb[,ss]=pb[,ss]+as.matrix(x[,ii,drop=FALSE]%*%G)
 cat(lib,'\n');flush.console()
}
stopifnot(all(is.finite(pb)),all(pb>=0));saveRDS(pb,file.path(root,'inputs/fine_decontx_pseudobulk.rds'))
fwrite(data.frame(gene_id=rownames(pb),pb,check.names=FALSE),file.path(root,'inputs/fine_decontx_pseudobulk.tsv.gz'),sep='\t')
cat('COMPLETE\n')
