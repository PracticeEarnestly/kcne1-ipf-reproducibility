suppressPackageStartupMessages({library(data.table);library(Matrix)})
root=normalizePath(commandArgs(trailingOnly=TRUE)[1]);libs=fread(file.path(root,'inputs/libraries.tsv'))$library
md=fread(file.path(root,'inputs/pseudobulk_coldata.tsv'));genes=fread(file.path(root,'inputs/genes.tsv'))
samples=md$sample;ng=nrow(genes)
for(scheme in c('author','merged')){
 sums=list(parent=matrix(0,ng,length(samples)),core=matrix(0,ng,length(samples)))
 for(lib in libs){
  path=file.path(root,'decontx',scheme,lib)
  stopifnot(file.exists(file.path(path,'COMPLETE.txt')))
  a=readRDS(file.path(path,'pseudobulk.rds'))
  for(part in names(sums)){
   stopifnot(identical(rownames(a[[part]]),genes$gene_id))
   j=match(colnames(a[[part]]),samples);stopifnot(!anyNA(j))
   sums[[part]][,j]=sums[[part]][,j,drop=FALSE]+a[[part]]
  }
 }
 for(part in names(sums)){
  colnames(sums[[part]])=samples;rownames(sums[[part]])=genes$gene_id
  fwrite(data.table(gene_id=genes$gene_id,sums[[part]]),file.path(root,'inputs',paste0('decontx_',scheme,'_',part,'_pseudobulk.tsv.gz')),sep='\t')
 }
}
cat('Corrected donor aggregation COMPLETE\n')
