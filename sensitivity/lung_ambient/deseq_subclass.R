# Raw integer counts only: matched parent/core and composition-covariate models.
suppressPackageStartupMessages({library(DESeq2);library(data.table)})
args=commandArgs(trailingOnly=TRUE);root=normalizePath(args[1]);state=args[2]
out=file.path(root,'results/deseq');dir.create(out,recursive=TRUE,showWarnings=FALSE)
load_counts=function(name){a=fread(file.path(root,'inputs',paste0(name,'_pseudobulk.tsv.gz')),data.table=FALSE);x=as.matrix(a[,-1]);rownames(x)=a[,1];storage.mode(x)='integer';x}
parent=load_counts('raw_parent');core=load_counts('raw_core')
md=fread(file.path(root,'inputs/pseudobulk_coldata.tsv'),data.table=FALSE,colClasses=c(subject='character'))
genes=fread(file.path(root,'inputs/genes.tsv'),data.table=FALSE)
md=md[md$cell_type==state & md$n_cells>=10,]
md$disease=factor(md$disease,levels=c('Control','IPF'));md$sex=factor(md$sex,levels=c('Female','Male'))
plans=list(matched_parent=list(subset='parent',d=md[md$n_core>=10,],formula=~age_centered+sex+disease),core_only=list(subset='core',d=md[md$n_core>=10,],formula=~age_centered+sex+disease))
if(state=='Macrophage_Alveolar')plans$composition_adjusted=list(subset='parent',d=md,formula=~age_centered+sex+CellCycle_fraction+other_author_flags_fraction+disease)
if(state=='cMonocyte')plans$composition_adjusted=list(subset='parent',d=md,formula=~age_centered+sex+other_author_flags_fraction+disease)
summ=list();diagnostics=list()
for(tag in names(plans)){
 spec=plans[[tag]];d=spec$d;d$age_centered=(d$age-mean(d$age))/10;rownames(d)=d$sample
 design=model.matrix(spec$formula,d)
 # Scale nonintercept columns before condition diagnostics; age units cannot drive the check.
 scaled=scale(design[,-1,drop=FALSE]);condition=kappa(cbind(1,scaled),exact=TRUE)
 rank=qr(design)$rank
 if(rank<ncol(design)||condition>30){diagnostics[[tag]]=data.frame(cell_type=state,model=tag,status='NOT_ESTIMABLE_COLLINEAR',condition_number=condition);next}
 ref=parent[,d$sample,drop=FALSE];keep=rowSums(ref>0)>=ceiling(.25*ncol(ref))
 x=if(spec$subset=='parent')parent[keep,d$sample,drop=FALSE] else core[keep,d$sample,drop=FALSE]
 warning_log=character()
 fit=withCallingHandlers(DESeq(DESeqDataSetFromMatrix(x,d,spec$formula),quiet=TRUE),warning=function(w){warning_log<<-c(warning_log,conditionMessage(w));invokeRestart('muffleWarning')})
 rr=as.data.frame(results(fit,contrast=c('disease','IPF','Control'),independentFiltering=FALSE,cooksCutoff=FALSE))
 rr$gene_id=rownames(rr);rr$gene_symbol=genes$gene_symbol[match(rr$gene_id,genes$gene_id)]
 rr$FDR_genomewide=NA_real_;valid=is.finite(rr$pvalue);rr$FDR_genomewide[valid]=p.adjust(rr$pvalue[valid],'BH')
 rr$CI_low=rr$log2FoldChange-1.96*rr$lfcSE;rr$CI_high=rr$log2FoldChange+1.96*rr$lfcSE
 rr$beta_converged=mcols(fit)$betaConv
 fwrite(rr,file.path(out,paste0(state,'_',tag,'_genomewide.tsv.gz')),sep='\t')
 k=rr[rr$gene_symbol=='KCNE1',];k$cell_type=state;k$model=tag;k$n_control=sum(d$disease=='Control');k$n_IPF=sum(d$disease=='IPF');k$genes_tested=sum(valid);summ[[tag]]=k
 diagnostics[[tag]]=data.frame(cell_type=state,model=tag,status=ifelse(k$beta_converged,'PASS','KCNE1_NONCONVERGENCE'),condition_number=condition,nonconverged_genes=sum(!mcols(fit)$betaConv,na.rm=TRUE),warnings=paste(unique(warning_log),collapse=' | '))
 saveRDS(list(design=spec$formula,coldata=d,gene_ids=rownames(x),size_factors=sizeFactors(fit),KCNE1=k),file.path(out,paste0(state,'_',tag,'_metadata.rds')))
 cat(state,tag,k$log2FoldChange,k$FDR_genomewide,'\n');flush.console()
}
fwrite(rbindlist(summ,fill=TRUE),file.path(out,paste0(state,'_KCNE1.tsv')),sep='\t')
fwrite(rbindlist(diagnostics,fill=TRUE),file.path(out,paste0(state,'_diagnostics.tsv')),sep='\t')
writeLines(capture.output(sessionInfo()),file.path(out,paste0(state,'_sessionInfo.txt')))
