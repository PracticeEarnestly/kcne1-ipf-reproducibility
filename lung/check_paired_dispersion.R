suppressPackageStartupMessages(library(lme4))
a=commandArgs(TRUE);root=normalizePath(a[1]);p=readRDS(file.path(root,'results/age_sex_by_state_adjusted_complete_pair_dispersion_checked.rds'));dat=model.frame(p);dat$library_size=exp(model.offset(dat));fml=formula(p);ctl=glmerControl(optimizer='bobyqa',optCtrl=list(maxfun=200000))
rows=list(data.frame(theta=getME(p,'glmer.nb.theta'),logLik=as.numeric(logLik(p)),role='glmer.nb fitted value'))
for(th in c(10,20,50)){z=glmer(fml,data=dat,family=MASS::negative.binomial(theta=th),control=ctl);rows[[length(rows)+1]]=data.frame(theta=th,logLik=as.numeric(logLik(z)),role='likelihood diagnostic only')}
d=do.call(rbind,rows);write.table(d,file.path(root,'qa/paired_dispersion_profile_spotcheck.tsv'),sep='\t',row.names=FALSE,quote=FALSE);print(d)
