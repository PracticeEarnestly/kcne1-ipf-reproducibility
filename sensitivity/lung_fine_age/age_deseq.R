suppressPackageStartupMessages({library(DESeq2);library(data.table)})
stopifnot(getRversion()=='4.4.3',packageVersion('DESeq2')=='1.46.0')
a=commandArgs(TRUE);root=normalizePath(a[1]);state=a[2];upper=if(length(a)>=3)as.numeric(a[3]) else 78
src=file.path(Sys.getenv('KCNE1_LUNG_AMBIENT_RUN'),'inputs')
out=file.path(root,if(upper==78)'results/age_deseq' else 'results/age_strict_deseq');dir.create(out,recursive=TRUE,showWarnings=FALSE)
md=fread(file.path(src,'pseudobulk_coldata.tsv'),data.table=FALSE,colClasses=c(subject='character'))
md=md[md$cell_type==state & md$n_cells>=10 & md$age>=54 & md$age<=upper,]
md$disease=factor(md$disease,c('Control','IPF'));md$sex=factor(md$sex,c('Female','Male'));md$age_per10=(md$age-mean(md$age))/10;rownames(md)=md$sample
z=fread(cmd=paste('gzip -dc',shQuote(file.path(src,'raw_parent_pseudobulk.tsv.gz'))),data.table=FALSE)
x=as.matrix(z[,-1]);rownames(x)=z[,1];x=x[,md$sample,drop=FALSE];storage.mode(x)='integer'
keep=rowSums(x>0)>=ceiling(.25*ncol(x));x=x[keep,,drop=FALSE]
mm=model.matrix(~age_per10+sex+disease,md);stopifnot(qr(mm)$rank==ncol(mm))
ww=character();fit=withCallingHandlers(DESeq(DESeqDataSetFromMatrix(x,md,~age_per10+sex+disease),quiet=TRUE),warning=function(w){ww<<-c(ww,conditionMessage(w));invokeRestart('muffleWarning')})
r=as.data.frame(results(fit,contrast=c('disease','IPF','Control'),independentFiltering=FALSE,cooksCutoff=FALSE))
g=fread(file.path(src,'genes.tsv'),data.table=FALSE)
r$gene_id=rownames(r);r$gene_symbol=g$gene_symbol[match(r$gene_id,g$gene_id)];r$FDR_genomewide=p.adjust(r$pvalue,'BH')
r$CI_low=r$log2FoldChange-qnorm(.975)*r$lfcSE;r$CI_high=r$log2FoldChange+qnorm(.975)*r$lfcSE;r$beta_converged=mcols(fit)$betaConv
fwrite(r,file.path(out,paste0(state,'_genomewide.tsv.gz')),sep='\t')
k=r[r$gene_symbol=='KCNE1',];k$cell_type=state;k$n_control=sum(md$disease=='Control');k$n_IPF=sum(md$disease=='IPF');k$genes_tested=sum(is.finite(r$pvalue));k$age_min=min(md$age);k$age_max=max(md$age)
fwrite(k,file.path(out,paste0(state,'_KCNE1.tsv')),sep='\t');fwrite(md,file.path(out,paste0(state,'_donors.tsv')),sep='\t')
fwrite(data.frame(cell_type=state,status=ifelse(k$beta_converged,'PASS','NONCONVERGED'),warnings=paste(unique(ww),collapse=' | '),nonconverged_genes=sum(!r$beta_converged,na.rm=TRUE)),file.path(out,paste0(state,'_diagnostics.tsv')),sep='\t')
saveRDS(fit,file.path(out,paste0(state,'_fit.rds')));writeLines(capture.output(sessionInfo()),file.path(out,paste0(state,'_sessionInfo.txt')));print(k)
