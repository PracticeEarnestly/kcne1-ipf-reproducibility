if(nzchar(Sys.getenv('KCNE1_VOOM_R_LIBS'))) .libPaths(c(Sys.getenv('KCNE1_VOOM_R_LIBS'),.libPaths()))
suppressPackageStartupMessages(library(lme4))
stopifnot(getRversion()=='4.1.3',packageVersion('lme4')=='1.1.37',packageVersion('Matrix')=='1.6.4')
options(digits=17);a=commandArgs(TRUE);root=normalizePath(a[1]);upper=if(length(a)>=2)as.numeric(a[2]) else 78
out=file.path(root,if(upper==78)'results/age_NB' else 'results/age_strict_NB');dir.create(out,recursive=TRUE,showWarnings=FALSE)
d=read.delim(file.path(Sys.getenv('KCNE1_REPRO_ROOT'),'data/processed/GSE136831_KCNE1_interaction_model_input.tsv'),colClasses=c(subject='character'))
dm=read.delim(Sys.getenv('KCNE1_LUNG_DEMOGRAPHICS'),colClasses=c(subject='character'))
d$age=dm$age[match(d$subject,dm$subject)];d$sex=dm$sex[match(d$subject,dm$subject)];d=d[d$age>=54 & d$age<=upper,]
states=c('Macrophage','Macrophage_Alveolar','cMonocyte','ncMonocyte');d$cell_type=factor(d$cell_type,states);d$disease=factor(d$disease,c('Control','IPF'));d$sex=factor(d$sex,c('Female','Male'));d$subject=factor(d$subject);d$age_per10=(d$age-mean(unique(d[,c('subject','age')])$age))/10
tab=function(x,n)write.table(x,file.path(out,paste0(n,'.tsv')),sep='\t',quote=FALSE,row.names=FALSE,na='NA')
tab(d,'model_input');diags=list()
fitone=function(form,dat,name){
 fits=list()
 for(opt in c('bobyqa','nloptwrap')){
  nm=paste(name,opt,sep='_');w=character();ctl=glmerControl(optimizer=opt,optCtrl=if(opt=='bobyqa')list(maxfun=200000) else list(maxeval=200000))
  cat('Fitting',nm,'\n');flush.console()
  f=tryCatch(withCallingHandlers({
    g=glmer(form,data=dat,family=MASS::negative.binomial(theta=20),control=ctl)
    getFromNamespace('optTheta','lme4')(g,interval=log(c(.1,1e5)),tol=5e-5,control=ctl)
  },warning=function(z){w<<-c(w,conditionMessage(z));invokeRestart('muffleWarning')}),error=function(e){writeLines(conditionMessage(e),file.path(out,paste0(nm,'_error.txt')));NULL})
  if(is.null(f))next
  saveRDS(f,file.path(out,paste0(nm,'.rds')))
  h=f@optinfo$derivs$Hessian;g=f@optinfo$derivs$gradient;sg=tryCatch(solve(chol(h),g),error=function(e)NA_real_)
  z=data.frame(model=name,optimizer=opt,n_donors=nlevels(dat$subject),n_libraries=nrow(dat),singular=isSingular(f),optimizer_code=paste(f@optinfo$conv$opt,collapse=';'),convergence_message=paste(f@optinfo$conv$lme4$messages,collapse=';'),warnings=paste(unique(w),collapse=' | '),min_hessian_eigenvalue=min(eigen(h,symmetric=TRUE,only.values=TRUE)$values),max_scaled_gradient=max(abs(sg)),logLik=as.numeric(logLik(f)),NB_theta=getME(f,'glmer.nb.theta'))
  z$PASS=!z$singular && z$optimizer_code=='0' && !nzchar(z$convergence_message) && z$min_hessian_eigenvalue>0 && is.finite(z$max_scaled_gradient) && z$max_scaled_gradient<.002 && z$NB_theta>.101 && z$NB_theta<99900
  diags[[nm]]<<-z;tab(do.call(rbind,diags),'diagnostics');if(z$PASS)fits[[nm]]=f
 }
 if(!length(fits))return(NULL)
 f=fits[[which.max(vapply(fits,function(z)as.numeric(logLik(z)),numeric(1)))]]
 if(length(fits)==2){tab(data.frame(model=name,logLik_difference=as.numeric(logLik(fits[[1]])-logLik(fits[[2]])),max_coefficient_difference=max(abs(fixef(fits[[1]])-fixef(fits[[2]])))),paste0(name,'_optimizer_agreement'))}
 tab(data.frame(term=names(fixef(f)),beta_ln=fixef(f)),paste0(name,'_coefficients'));v=as.data.frame(as.matrix(vcov(f)));v$term=rownames(v);tab(v,paste0(name,'_covariance'));saveRDS(f,file.path(out,paste0(name,'_selected.rds')));f
}
full=KCNE1_count~age_per10+sex+disease*cell_type+offset(log(library_size))+(1|subject)
red=KCNE1_count~age_per10+sex+disease+cell_type+offset(log(library_size))+(1|subject)
f=fitone(full,d,'full');fr=fitone(red,d,'reduced')
calc=function(f,v,label,model){b=sum(v*fixef(f));s=sqrt(drop(t(v)%*%as.matrix(vcov(f))%*%v));data.frame(model=model,contrast=label,beta_ln=b,SE_ln=s,CI_low_ln=b-qnorm(.975)*s,CI_high_ln=b+qnorm(.975)*s,beta_log2=b/log(2),SE_log2=s/log(2),CI_low_log2=(b-qnorm(.975)*s)/log(2),CI_high_log2=(b+qnorm(.975)*s)/log(2),P=2*pnorm(-abs(b/s)))}
if(!is.null(f)){
 ev=function(st){v=setNames(rep(0,length(fixef(f))),names(fixef(f)));v['diseaseIPF']=1;if(st!='Macrophage')v[paste0('diseaseIPF:cell_type',st)]=1;v}
 ct=do.call(rbind,lapply(combn(states,2,simplify=FALSE),function(p)calc(f,ev(p[1])-ev(p[2]),paste(p,collapse=' minus '),'age_overlap_full')));ct$BH_six_contrasts=p.adjust(ct$P,'BH');tab(ct,'pairwise_contrasts')
}
if(!is.null(f)&&!is.null(fr)){
 chi=2*as.numeric(logLik(f)-logLik(fr));df=attr(logLik(f),'df')-attr(logLik(fr),'df');stopifnot(chi>=0,df==3);tab(data.frame(Chisq=chi,df=df,P=pchisq(chi,df,lower.tail=FALSE)),'omnibus')
}
ids=intersect(as.character(d$subject[d$cell_type=='cMonocyte']),as.character(d$subject[d$cell_type=='Macrophage_Alveolar']));p=droplevels(d[d$subject%in%ids & d$cell_type%in%c('cMonocyte','Macrophage_Alveolar'),]);p$cell_type=factor(p$cell_type,c('cMonocyte','Macrophage_Alveolar'))
fp=fitone(full,p,'complete_pair')
if(!is.null(fp)){v=setNames(rep(0,length(fixef(fp))),names(fixef(fp)));v['diseaseIPF:cell_typeMacrophage_Alveolar']=1;tab(calc(fp,v,'Macrophage_Alveolar minus cMonocyte','age_overlap_complete_pair'),'complete_pair_contrast')}
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'));cat('COMPLETE\n')
