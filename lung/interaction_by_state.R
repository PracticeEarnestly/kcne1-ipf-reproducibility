#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(lme4))
stopifnot(getRversion()=='4.1.3',packageVersion('lme4')=='1.1.37',packageVersion('Matrix')=='1.6.4')
options(digits=17)
a=commandArgs(TRUE);root=normalizePath(a[1]);input=normalizePath(a[2]);age_unit_years=if(length(a)>=3)as.numeric(a[3]) else 10;stopifnot(age_unit_years%in%c(1,10));out=file.path(root,'results');dir.create(out,recursive=TRUE,showWarnings=FALSE)
d=read.delim(input,colClasses=c(subject='character'));dm=read.delim(file.path(root,'inputs/donor_demographics_published_Table_S1.tsv'),colClasses=c(subject='character'))
d$age=dm$age[match(d$subject,dm$subject)];d$sex=dm$sex[match(d$subject,dm$subject)];stopifnot(!anyNA(d),nrow(d)==221,length(unique(d$subject))==60,all(d$library_size>0))
states=c('Macrophage','Macrophage_Alveolar','cMonocyte','ncMonocyte');d$disease=factor(d$disease,c('Control','IPF'));d$cell_type=factor(d$cell_type,states);d$sex=factor(d$sex,c('Female','Male'));d$subject=factor(d$subject);d$age_centered=(d$age-mean(dm$age[dm$disease%in%c('Control','IPF')]))/age_unit_years
writeLines(paste('Centered age coefficient unit in years:',age_unit_years),file.path(out,'age_covariate_unit.txt'))
pre='age_sex_by_state_adjusted';diags=list();if(file.exists(file.path(out,'age_sex_by_state_adjusted_diagnostics.tsv'))){old=read.delim(file.path(out,'age_sex_by_state_adjusted_diagnostics.tsv'),stringsAsFactors=FALSE);if(!'NB_theta'%in%names(old)){old$NB_theta=vapply(old$model,function(m)getME(readRDS(file.path(out,paste0(m,'.rds'))),'glmer.nb.theta'),numeric(1))};diags=split(old,sub('^age_sex_by_state_adjusted_','',old$model))}
tab=function(x,n)write.table(x,file.path(out,paste0(pre,'_',n,'.tsv')),sep='\t',row.names=FALSE,quote=FALSE,na='NA')
runfit=function(form,dat,name,opt='bobyqa'){
 cache=file.path(out,paste0(pre,'_',name,'.rds'));cached=file.exists(cache)
 w=character();ctl=glmerControl(optimizer=opt,optCtrl=if(opt=='bobyqa')list(maxfun=200000) else list(maxeval=200000))
 cat('Fitting',name,opt,'\n');flush.console()
 f=if(cached)readRDS(cache) else withCallingHandlers(if(grepl('complete_pair_dispersion_checked',name)) {g0=glmer(form,data=dat,family=MASS::negative.binomial(theta=20),control=ctl);getFromNamespace('optTheta','lme4')(g0,interval=log(c(0.1,1e5)),tol=5e-5,control=ctl)} else glmer.nb(form,data=dat,control=ctl),warning=function(z){w<<-c(w,conditionMessage(z));invokeRestart('muffleWarning')})
 if(cached){old_diag=read.delim(file.path(out,paste0(pre,'_diagnostics.tsv')),stringsAsFactors=FALSE);w=old_diag$warnings[old_diag$model==paste0(pre,'_',name)];w=w[!is.na(w)&nzchar(w)]}
 if(!cached)saveRDS(f,cache);if(!cached)writeLines(c(w,capture.output(summary(f)),capture.output(str(f@optinfo))),file.path(out,paste0(pre,'_',name,'_summary.txt')))
 h=f@optinfo$derivs$Hessian;g=f@optinfo$derivs$gradient;sg=tryCatch(solve(chol(h),g),error=function(e)NA_real_)
 diag=data.frame(model=paste0(pre,'_',name),optimizer=opt,NB_theta=getME(f,'glmer.nb.theta'),age_unit_years=age_unit_years,n_libraries=nrow(dat),n_donors=nlevels(dat$subject),singular=isSingular(f),optimizer_code=paste(f@optinfo$conv$opt,collapse=';'),convergence_message=paste(f@optinfo$conv$lme4$messages,collapse=';'),warnings=paste(unique(w),collapse=' | '),min_hessian_eigenvalue=min(eigen(h,symmetric=TRUE,only.values=TRUE)$values),max_scaled_gradient=max(abs(sg)),logLik=as.numeric(logLik(f)))
 diag$final_diagnostics_pass=!diag$singular && diag$optimizer_code=='0' && !nzchar(diag$convergence_message) && diag$min_hessian_eigenvalue>0 && is.finite(diag$max_scaled_gradient) && diag$max_scaled_gradient<.002
 diags[[name]]<<-diag;tab(do.call(rbind,diags),'diagnostics')
 tab(data.frame(term=names(fixef(f)),beta=fixef(f)),paste0(name,'_coefficients'));v=as.data.frame(as.matrix(vcov(f)));v$term=rownames(v);tab(v,paste0(name,'_covariance'))
 list(f=f,diag=diag,warning=length(w)>0)
}
fitone=function(form,dat,name){
 z=tryCatch(runfit(form,dat,name),error=function(e){writeLines(conditionMessage(e),file.path(out,paste0(pre,'_',name,'_initial_error.txt')));NULL})
 if(is.null(z)){
  alt=runfit(form,dat,paste0(name,'_nloptwrap'),'nloptwrap')
  if(!alt$diag$final_diagnostics_pass)stop('Alternate optimizer diagnostics fail; human review required')
  writeLines('Initial bobyqa fit failed; same-formula nloptwrap fit passed final diagnostics.',file.path(out,paste0(pre,'_',name,'_optimizer_selection.txt')))
  return(alt$f)
 }
 if(z$warning || !z$diag$final_diagnostics_pass || grepl('dispersion_checked',name)){
  alt=runfit(form,dat,paste0(name,'_nloptwrap'),'nloptwrap')
  tab(data.frame(model=name,max_coefficient_difference=max(abs(fixef(z$f)-fixef(alt$f))),logLik_difference=as.numeric(logLik(alt$f)-logLik(z$f)),primary_pass=z$diag$final_diagnostics_pass,alternate_pass=alt$diag$final_diagnostics_pass),paste0(name,'_optimizer_comparison'))
  if(!z$diag$final_diagnostics_pass)stop('Primary final diagnostics fail; human review required')
  if(!alt$diag$final_diagnostics_pass)writeLines('Primary final diagnostics passed; alternate optimizer did not converge. This is not concordant optimizer validation.',file.path(out,paste0(pre,'_',name,'_crosscheck_limit.txt')))
 }
 z$f
}
full=KCNE1_count~(age_centered+sex+disease)*cell_type+offset(log(library_size))+(1|subject)
reduced=KCNE1_count~(age_centered+sex)*cell_type+disease+offset(log(library_size))+(1|subject)
f=fitone(full,d,'full');fr=fitone(reduced,d,'reduced');lt=anova(fr,f,test='Chisq');df=attr(logLik(f),'df')-attr(logLik(fr),'df');stopifnot(df==3)
tab(data.frame(model=pre,Chisq=lt$Chisq[2],df=df,P=lt$`Pr(>Chisq)`[2]),'omnibus')
calc=function(f,v,label){b=sum(v*fixef(f));s=sqrt(drop(t(v)%*%as.matrix(vcov(f))%*%v));lo=b-qnorm(.975)*s;hi=b+qnorm(.975)*s;data.frame(model=pre,contrast=label,beta_ln=b,SE_ln=s,CI_low_ln=lo,CI_high_ln=hi,beta_log2=b/log(2),SE_log2=s/log(2),CI_low_log2=lo/log(2),CI_high_log2=hi/log(2),P=2*pnorm(-abs(b/s)))}
ev=function(st){v=setNames(rep(0,length(fixef(f))),names(fixef(f)));v['diseaseIPF']=1;if(st!='Macrophage')v[paste0('diseaseIPF:cell_type',st)]=1;v}
ct=do.call(rbind,lapply(combn(states,2,simplify=FALSE),function(p)calc(f,ev(p[1])-ev(p[2]),paste(p,collapse=' minus '))));ct$FDR_six_contrasts=p.adjust(ct$P,'BH');tab(ct,'all_pairwise_contrasts')
ids=intersect(as.character(d$subject[d$cell_type=='cMonocyte']),as.character(d$subject[d$cell_type=='Macrophage_Alveolar']));p=droplevels(d[d$subject%in%ids & d$cell_type%in%c('cMonocyte','Macrophage_Alveolar'),]);p$cell_type=factor(p$cell_type,c('cMonocyte','Macrophage_Alveolar'));stopifnot(nrow(p)==116,nlevels(p$subject)==58)
fp=fitone(full,p,'complete_pair_dispersion_checked');baseline_fit=if(length(a)>=4)a[4] else file.path(root,'results/age_sex_adjusted_complete_pair.rds');stopifnot(file.exists(baseline_fit));reference=readRDS(baseline_fit);if(as.numeric(logLik(fp))<as.numeric(logLik(reference))-1e-4)stop('Expanded paired model likelihood is worse than its nested primary model; dispersion optimization needs review. No paired inference exported.');v=setNames(rep(0,length(fixef(fp))),names(fixef(fp)));v['diseaseIPF:cell_typeMacrophage_Alveolar']=1;tab(calc(fp,v,'Macrophage_Alveolar minus cMonocyte'),'complete_pair_contrast')
writeLines(capture.output(sessionInfo()),file.path(root,'qa/NB_by_state_sessionInfo.txt'));cat('COMPLETE\n')
