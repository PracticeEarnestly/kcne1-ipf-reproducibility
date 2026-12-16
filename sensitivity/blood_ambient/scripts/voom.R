extra_lib=Sys.getenv('KCNE1_VOOM_R_LIBS', unset='')
if(nzchar(extra_lib)) .libPaths(c(extra_lib,.libPaths()))
suppressPackageStartupMessages({library(edgeR);library(limma);library(data.table)})
stopifnot(getRversion()=='4.1.3',packageVersion('limma')=='3.50.3',packageVersion('edgeR')=='3.36.0');options(digits=17)
a=commandArgs(TRUE);root=normalizePath(a[1]);comp=a[2];out=file.path(root,'results/voom');dir.create(out,recursive=TRUE,showWarnings=FALSE)
readc=function(v){d=fread(cmd=paste('gzip -dc',shQuote(file.path(root,'inputs',paste0(v,'_',comp,'.tsv.gz')))),header=TRUE,check.names=FALSE);x=as.matrix(d[,-1,with=FALSE]);rownames(x)=d[[1]];x}
raw=readc('raw');md=fread(file.path(root,'inputs/pseudobulk_coldata.tsv'),colClasses=c(patient_id='character'));md=md[compartment==comp];md=md[match(colnames(raw),patient_id)]
keep=if(grepl('^guided_',comp))rowSums(raw>=10)>=max(3,ceiling(.25*ncol(raw))) else rowSums(raw>0)>=9
md$age=md$age_years-mean(md$age_years);md$sex=factor(md$sex,c('Female','Male'));md$disease=factor(md$disease,c('Control','IPF'));design=model.matrix(~age+sex+disease,md);stopifnot(qr(design)$rank==4)
rows=list()
for(variant in c('raw','decontx_broad','decontx_merged')){
 x=readc(variant)[keep,,drop=FALSE];w=character()
 z=withCallingHandlers({d=calcNormFactors(DGEList(x),method='TMM');v=voom(d,design,plot=FALSE);f=eBayes(lmFit(v,design));list(d=d,f=f,v=v)},warning=function(q){w<<-c(w,conditionMessage(q));invokeRestart('muffleWarning')})
 f=z$f;j=which(colnames(design)=='diseaseIPF');b=f$coefficients[,j];se=f$stdev.unscaled[,j]*sqrt(f$s2.post);tc=qt(.975,f$df.total);p=f$p.value[,j];p[rowSums(x)==0]=NA
 t=data.frame(gene=rownames(x),log2FC=b,SE=se,CI_low=b-tc*se,CI_high=b+tc*se,P=p,FDR=p.adjust(p,'BH'))
 fwrite(t,file.path(out,paste0(variant,'_',comp,'_genomewide.tsv.gz')),sep='\t');k=t[t$gene%in%c('KCNE1','TOLLIP','RPUSD2','ZNF672','TOMM40L','PSMB1'),];k$variant=variant;k$compartment=comp;k$n_control=13;k$n_IPF=25;k$genes_input=nrow(x);k$warnings=paste(unique(w),collapse=' | ');rows[[variant]]=k
 fwrite(data.frame(patient_id=colnames(x),z$d$samples),file.path(out,paste0(variant,'_',comp,'_normalization.tsv')),sep='\t');saveRDS(list(design=design,fit=f,voom=z$v),file.path(out,paste0(variant,'_',comp,'_fit.rds')))
}
fwrite(rbindlist(rows),file.path(out,paste0(comp,'_selected.tsv')),sep='\t');writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'));cat('COMPLETE voom',comp,'\n')
