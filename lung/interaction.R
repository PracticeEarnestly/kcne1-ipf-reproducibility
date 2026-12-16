# --by-state-only runs the separate sensitivity; existing primary caches are untouched.
.dispatch <- commandArgs(trailingOnly=TRUE)
if(length(.dispatch)>=3 && .dispatch[3]=='--by-state-only') {
 .script <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value=TRUE)[1])
 .input <- file.path(.dispatch[2], 'data/processed/GSE136831_KCNE1_interaction_model_input.tsv')
 .status <- system2(file.path(R.home('bin'),'Rscript'), c(shQuote(file.path(dirname(.script),'interaction_by_state.R')), shQuote(.dispatch[1]), shQuote(.input)))
 quit(status=.status)
}
suppressPackageStartupMessages(library(lme4))
args=commandArgs(trailingOnly=TRUE);root=normalizePath(args[1]);repro=normalizePath(args[2]);out=file.path(root,'results')
d=read.delim(file.path(repro,'data/processed/GSE136831_KCNE1_interaction_model_input.tsv'),stringsAsFactors=FALSE,colClasses=c(subject='character'))
dm=read.delim(file.path(root,'inputs/donor_demographics_published_Table_S1.tsv'),stringsAsFactors=FALSE,colClasses=c(subject='character'))
d$age=dm$age[match(d$subject,dm$subject)];d$sex=dm$sex[match(d$subject,dm$subject)];stopifnot(!anyNA(d),nrow(d)==221)
states=c('Macrophage','Macrophage_Alveolar','cMonocyte','ncMonocyte');d$disease=factor(d$disease,c('Control','IPF'));d$cell_type=factor(d$cell_type,states);d$sex=factor(d$sex,c('Female','Male'));d$subject=factor(d$subject);d$age_centered=d$age-mean(dm$age[dm$disease %in% c('Control','IPF')])
writeLines(capture.output(sessionInfo()),file.path(root,'qa/NB_sessionInfo.txt'))
control=glmerControl(optimizer='bobyqa',optCtrl=list(maxfun=200000));diags=list();contrasts=list();omni=list();k=0
tab=function(x,n)write.table(x,file.path(out,n),sep='\t',row.names=FALSE,quote=FALSE,na='NA')
fitone=function(formula,dat,name){
 w=character();cache=file.path(out,paste0(name,'.rds'));cat(if(file.exists(cache))'Reading saved fit' else 'Fitting',name,'\n');flush.console();f=if(file.exists(cache))readRDS(cache) else withCallingHandlers(glmer.nb(formula,data=dat,control=control),warning=function(z){w<<-c(w,conditionMessage(z));invokeRestart('muffleWarning')})
 saveRDS(f,file.path(out,paste0(name,'.rds')));writeLines(c(w,capture.output(summary(f)),capture.output(str(f@optinfo))),file.path(out,paste0(name,'_summary.txt')))
 h=f@optinfo$derivs$Hessian;g=f@optinfo$derivs$gradient;sg=tryCatch(solve(chol(h),g),error=function(e)NA_real_)
 diag=data.frame(model=name,n_libraries=nrow(dat),n_donors=nlevels(dat$subject),singular=isSingular(f),optimizer_code=paste(f@optinfo$conv$opt,collapse=';'),convergence_message=paste(f@optinfo$conv$lme4$messages,collapse=';'),warnings=paste(unique(w),collapse=' | '),min_hessian_eigenvalue=min(eigen(h,symmetric=TRUE,only.values=TRUE)$values),max_scaled_gradient=max(abs(sg)),logLik=as.numeric(logLik(f)))
 diags[[name]]<<-diag;tab(do.call(rbind,diags),'NB_diagnostics.tsv')
 co=data.frame(term=names(fixef(f)),beta=fixef(f));tab(co,paste0(name,'_coefficients.tsv'));vc=as.data.frame(as.matrix(vcov(f)));vc$term=rownames(vc);tab(vc,paste0(name,'_covariance.tsv'))
 if(diag$singular||nzchar(diag$convergence_message)||diag$min_hessian_eigenvalue<=0)stop('Model diagnostics fail; no optimizer tuning')
 f
}
calc=function(f,v,label,model){b=sum(v*fixef(f));s=sqrt(drop(t(v)%*%as.matrix(vcov(f))%*%v));data.frame(model=model,contrast=label,beta_ln=b,SE_ln=s,CI_low_ln=b-qnorm(.975)*s,CI_high_ln=b+qnorm(.975)*s,beta_log2=b/log(2),CI_low_log2=(b-qnorm(.975)*s)/log(2),CI_high_log2=(b+qnorm(.975)*s)/log(2),P=2*pnorm(-abs(b/s)))}
for(model in c('matched_unadjusted','age_sex_adjusted')){
 fml=if(model=='age_sex_adjusted')KCNE1_count~age_centered+sex+disease*cell_type+offset(log(library_size))+(1|subject) else KCNE1_count~disease*cell_type+offset(log(library_size))+(1|subject)
 red=if(model=='age_sex_adjusted')KCNE1_count~age_centered+sex+disease+cell_type+offset(log(library_size))+(1|subject) else KCNE1_count~disease+cell_type+offset(log(library_size))+(1|subject)
 f=fitone(fml,d,paste0(model,'_full'));fr=fitone(red,d,paste0(model,'_reduced'));lrt=anova(fr,f,test='Chisq');omni[[model]]=data.frame(model=model,Chisq=lrt$Chisq[2],df=attr(logLik(f),'df')-attr(logLik(fr),'df'),P=lrt$`Pr(>Chisq)`[2]);tab(do.call(rbind,omni),'NB_omnibus.tsv')
 ev=function(st){v=setNames(rep(0,length(fixef(f))),names(fixef(f)));v['diseaseIPF']=1;if(st!='Macrophage')v[paste0('diseaseIPF:cell_type',st)]=1;v}
 con=do.call(rbind,lapply(combn(states,2,simplify=FALSE),function(p)calc(f,ev(p[1])-ev(p[2]),paste(p,collapse=' minus '),model)));con$FDR_six_contrasts=p.adjust(con$P,'BH');contrasts[[model]]=con;tab(do.call(rbind,contrasts),'NB_all_pairwise_contrasts.tsv')
 ids=intersect(as.character(d$subject[d$cell_type=='cMonocyte']),as.character(d$subject[d$cell_type=='Macrophage_Alveolar']));p=droplevels(d[d$subject %in% ids & d$cell_type %in% c('cMonocyte','Macrophage_Alveolar'),]);p$cell_type=factor(p$cell_type,c('cMonocyte','Macrophage_Alveolar'))
 fp=fitone(fml,p,paste0(model,'_complete_pair'));v=setNames(rep(0,length(fixef(fp))),names(fixef(fp)));v['diseaseIPF:cell_typeMacrophage_Alveolar']=1;pc=calc(fp,v,'Macrophage_Alveolar minus cMonocyte',model);tab(pc,paste0(model,'_complete_pair_contrast.tsv'))
}
cat('COMPLETE\n');print(do.call(rbind,contrasts));print(do.call(rbind,omni))
