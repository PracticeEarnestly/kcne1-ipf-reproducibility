# Exactly matched raw/corrected flows; floats retained and no cell-wise rounding.
# Explicit existing R 4.1 user-library; never load packages from the DecontX conda library.
if(nzchar(Sys.getenv('KCNE1_VOOM_R_LIBS'))) .libPaths(c(Sys.getenv('KCNE1_VOOM_R_LIBS'),.libPaths()))
suppressPackageStartupMessages({library(limma);library(edgeR);library(data.table)})
stopifnot(getRversion()=='4.1.3',packageVersion('limma')=='3.50.3',packageVersion('edgeR')=='3.36.0')
args=commandArgs(trailingOnly=TRUE);root=normalizePath(args[1]);cohort=args[2]
stopifnot(cohort %in% c('parent_all','core_matched','paired57'))
out=file.path(root,'results/voom',cohort);dir.create(out,recursive=TRUE,showWarnings=FALSE)
genes=fread(file.path(root,'inputs/genes.tsv'),data.table=FALSE)
md=fread(file.path(root,'inputs/pseudobulk_coldata.tsv'),data.table=FALSE,colClasses=c(subject='character'))
md=md[md$n_cells>=10,]
if(cohort!='parent_all')md=md[md$n_core>=10,]
if(cohort=='paired57'){
 md=md[md$cell_type %in% c('cMonocyte','Macrophage_Alveolar'),]
 donors=names(which(table(md$subject)==2));md=md[md$subject %in% donors,]
 stopifnot(length(donors)==57,nrow(md)==114)
}
rownames(md)=md$sample;md$disease=factor(md$disease,levels=c('Control','IPF'));md$sex=factor(md$sex,levels=c('Female','Male'));md$age_centered=(md$age-mean(md$age))/10
read_counts=function(name){d=fread(cmd=paste('gzip -dc',shQuote(file.path(root,'inputs',paste0(name,'_pseudobulk.tsv.gz')))),data.table=FALSE);x=as.matrix(d[,-1]);rownames(x)=d[,1];x[,md$sample,drop=FALSE]}
original=read_counts('raw_parent')
variants=c('raw_parent','decontx_author_parent','decontx_merged_parent')
if(cohort!='parent_all')variants=c(variants,'raw_core','decontx_author_core','decontx_merged_core')
within=list();interactions=list();diag=list();factors=list();k=0;di=0

fit_flow=function(x,design,block=NULL){
 warnings=character();rho=NA_real_
 result=withCallingHandlers({
  dge=calcNormFactors(DGEList(counts=x),method='TMM')
  v=voom(dge,design,plot=FALSE)
  if(!is.null(block)){
   rho=duplicateCorrelation(v,design,block=block)$consensus.correlation
   stopifnot(is.finite(rho),rho<1,rho> -1)
   v=voom(dge,design,plot=FALSE,block=block,correlation=rho)
   fit=lmFit(v,design,block=block,correlation=rho)
  }else fit=lmFit(v,design)
  list(fit=fit,dge=dge)
 },warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')})
 result$warnings=paste(unique(warnings),collapse=' | ');result$rho=rho;result
}
extract=function(fit,j,zero){
 b=fit$coefficients[,j];se=fit$stdev.unscaled[,j]*sqrt(fit$s2.post);tcrit=qt(.975,fit$df.total)
 p=fit$p.value[,j];p[zero]=NA_real_;b[zero]=NA_real_;se[zero]=NA_real_
 ans=data.frame(gene_id=rownames(fit$coefficients),log2FC=b,SE=se,CI_low=b-tcrit*se,CI_high=b+tcrit*se,P=p,FDR_genomewide=p.adjust(p,'BH'))
 ans$gene_symbol=genes$gene_symbol[match(ans$gene_id,genes$gene_id)];ans
}
for(variant in variants){
 x=read_counts(variant)
 if(cohort!='paired57')for(state in unique(md$cell_type)){
  d=md[md$cell_type==state,];design=model.matrix(~age_centered+sex+disease,d)
  keep=rowSums(original[,d$sample,drop=FALSE]>0)>=ceiling(.25*nrow(d))
  cc=x[keep,d$sample,drop=FALSE]
  f=fit_flow(cc,design);fit=eBayes(f$fit);rr=extract(fit,which(colnames(design)=='diseaseIPF'),rowSums(cc)==0)
  fwrite(rr,file.path(out,paste0(variant,'_',state,'_genomewide.tsv.gz')),sep='\t')
  a=rr[rr$gene_symbol=='KCNE1',];a$cell_type=state;a$variant=variant;a$cohort=cohort;a$n_control=sum(d$disease=='Control');a$n_IPF=sum(d$disease=='IPF');a$genes_tested=sum(is.finite(rr$P));k=k+1;within[[k]]=a
  di=di+1;diag[[di]]=data.frame(variant=variant,model=state,cohort=cohort,n_libraries=nrow(d),n_donors=length(unique(d$subject)),genes_retained=sum(keep),zero_after_correction=sum(rowSums(cc)==0),rho=f$rho,warnings=f$warnings)
  factors[[di]]=data.frame(sample=d$sample,variant=variant,model=state,cohort=cohort,f$dge$samples)
 }
 # Full disease-by-state model with donor correlation; no independent-cell tests.
 md$group=factor(paste(md$cell_type,md$disease,sep='_'))
 design=model.matrix(~0+group+age_centered+sex,md);colnames(design)=sub('^group','',colnames(design))
 stopifnot(qr(design)$rank==ncol(design))
 keep=rowSums(original>0)>=ceiling(.25*nrow(md));cc=x[keep,,drop=FALSE]
 f=fit_flow(cc,design,md$subject)
 C=matrix(0,nrow=ncol(design),ncol=if(cohort=='paired57')1 else 2,dimnames=list(colnames(design),if(cohort=='paired57')'AM_minus_classical' else c('AM_minus_classical','AM_minus_nonclassical')))
 targets=if(cohort=='paired57')'cMonocyte' else c('cMonocyte','ncMonocyte')
 for(j in seq_along(targets)){
  C['Macrophage_Alveolar_IPF',j]=1;C['Macrophage_Alveolar_Control',j]=-1;C[paste0(targets[j],'_IPF'),j]=-1;C[paste0(targets[j],'_Control'),j]=1
 }
 fit=eBayes(contrasts.fit(f$fit,C))
 for(j in seq_len(ncol(C))){
  rr=extract(fit,j,rowSums(cc)==0)
  fwrite(rr,file.path(out,paste0(variant,'_',colnames(C)[j],'_genomewide.tsv.gz')),sep='\t')
  a=rr[rr$gene_symbol=='KCNE1',];a$contrast=colnames(C)[j];a$variant=variant;a$cohort=cohort;a$n_donors=length(unique(md$subject));a$n_libraries=nrow(md);interactions[[length(interactions)+1]]=a
 }
 di=di+1;diag[[di]]=data.frame(variant=variant,model='interaction',cohort=cohort,n_libraries=nrow(md),n_donors=length(unique(md$subject)),genes_retained=sum(keep),zero_after_correction=sum(rowSums(cc)==0),rho=f$rho,warnings=f$warnings)
 factors[[di]]=data.frame(sample=md$sample,variant=variant,model='interaction',cohort=cohort,f$dge$samples)
 cat('COMPLETE',cohort,variant,'\n');flush.console()
}
if(length(within))fwrite(rbindlist(within),file.path(out,'KCNE1_within_state.tsv'),sep='\t')
ints=rbindlist(interactions);ints[,BH_planned_contrasts:=p.adjust(P,'BH'),by=variant]
fwrite(ints,file.path(out,'KCNE1_interactions.tsv'),sep='\t')
fwrite(rbindlist(diag),file.path(out,'diagnostics.tsv'),sep='\t')
fwrite(rbindlist(factors),file.path(out,'normalization.tsv'),sep='\t')
saveRDS(list(coldata=md,variants=variants,formula='~0 + cell_type_disease + age_per10years + sex; donor duplicateCorrelation',CI='nominal 95% moderated-t CI'),file.path(out,'analysis_metadata.rds'))
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
