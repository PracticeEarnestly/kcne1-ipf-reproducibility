if(nzchar(Sys.getenv('KCNE1_VOOM_R_LIBS'))) .libPaths(c(Sys.getenv('KCNE1_VOOM_R_LIBS'),.libPaths()))
suppressPackageStartupMessages(library(lme4));a=commandArgs(TRUE);root=normalizePath(a[1]);rows=list()
for(scope in c('age_NB','age_strict_NB'))for(model in c('full','reduced','complete_pair')){
 p=file.path(root,'results',scope,paste0(model,'_selected.rds'));if(!file.exists(p))next
 f=readRDS(p);dat=model.frame(f);dat$library_size=exp(model.offset(dat));theta=getME(f,'glmer.nb.theta');ll=as.numeric(logLik(f))
 for(mult in c(.5,1,2)){
  ww=character();z=withCallingHandlers(glmer(formula(f),data=dat,family=MASS::negative.binomial(theta=theta*mult),control=glmerControl(optimizer='bobyqa',optCtrl=list(maxfun=200000))),warning=function(w){ww<<-c(ww,conditionMessage(w));invokeRestart('muffleWarning')})
  rows[[length(rows)+1]]=data.frame(scope=scope,model=model,theta_multiplier=mult,theta=theta*mult,selected_logLik=ll,profile_logLik=as.numeric(logLik(z)),higher_than_selected=as.numeric(logLik(z))>ll+1e-3,warnings=paste(unique(ww),collapse=' | '))
 }
}
x=do.call(rbind,rows);write.table(x,file.path(root,'qa/age_dispersion_profile.tsv'),sep='\t',quote=FALSE,row.names=FALSE);print(x);stopifnot(!any(x$higher_than_selected))
