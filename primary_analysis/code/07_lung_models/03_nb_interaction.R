#!/usr/local/bin/Rscript
# Approved same-input lme4 refit. Frozen upstream results are read-only.
suppressPackageStartupMessages(library(lme4))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1)
run <- normalizePath(args[1], mustWork=TRUE)
input <- file.path(run, 'evidence/GSE136831_KCNE1_interaction_model_input.tsv')
prefix <- 'round5_nb_'
out <- function(folder, name) file.path(run, folder, paste0(prefix, name))
tab <- function(x, name) write.table(x,out('tables',name),sep='\t',row.names=FALSE,quote=FALSE,na='NA')
expected <- '24616bad85cee39e4e75ef35b5b4831116712da09b8e05b96a0070ee3714c222'
actual <- strsplit(system2('sha256sum',shQuote(input),stdout=TRUE),' ')[[1]][1]
stopifnot(identical(actual,expected), as.character(packageVersion('lme4'))=='1.1.37')
stopifnot(!file.exists(out('evidence','full.rds')))
writeLines(c(capture.output(sessionInfo()),paste('Input SHA256',actual)),out('evidence','sessionInfo.txt'))
d <- read.delim(input,stringsAsFactors=FALSE,check.names=FALSE)
stopifnot(nrow(d)==221, length(unique(d$subject))==60, !anyNA(d),
          all(d$KCNE1_count>=0 & d$KCNE1_count==floor(d$KCNE1_count)),
          all(is.finite(d$library_size) & d$library_size>0),
          !anyDuplicated(paste(d$subject,d$cell_type)),
          all(vapply(split(d$disease,d$subject),function(x) length(unique(x)),integer(1))==1L))
states <- c('Macrophage','Macrophage_Alveolar','cMonocyte','ncMonocyte')
stopifnot(setequal(unique(d$cell_type),states),setequal(unique(d$disease),c('Control','IPF')))
d$disease <- factor(d$disease,levels=c('Control','IPF'))
d$cell_type <- factor(d$cell_type,levels=states)
d$subject <- factor(d$subject)
ids <- intersect(as.character(d$subject[d$cell_type=='cMonocyte']),
                 as.character(d$subject[d$cell_type=='Macrophage_Alveolar']))
p <- droplevels(d[d$subject %in% ids & d$cell_type %in% c('cMonocyte','Macrophage_Alveolar'),])
p$cell_type <- factor(p$cell_type,levels=c('cMonocyte','Macrophage_Alveolar'))
stopifnot(length(ids)==58,nrow(p)==116,all(table(p$subject)==2),
          sum(!duplicated(p$subject) & p$disease=='Control')==26)
tab(p,'paired_model_input.tsv')
full_formula <- KCNE1_count ~ disease * cell_type + offset(log(library_size)) + (1 | subject)
reduced_formula <- KCNE1_count ~ disease + cell_type + offset(log(library_size)) + (1 | subject)
ctrl <- glmerControl(optimizer='bobyqa',optCtrl=list(maxfun=200000))
diags <- list()
fit_one <- function(formula,dat,name) {
  cat('\nFitting',name,'rows',nrow(dat),'subjects',nlevels(dat$subject),'\n')
  warnings <- character()
  fit <- withCallingHandlers(glmer.nb(formula,data=dat,control=ctrl),warning=function(w) {
    warnings <<- c(warnings,conditionMessage(w)); invokeRestart('muffleWarning')
  })
  saveRDS(fit,out('evidence',paste0(name,'.rds')))
  writeLines(c(paste('Captured warnings:',length(warnings)),warnings,capture.output(summary(fit)),
               capture.output(str(fit@optinfo))),out('evidence',paste0(name,'_fit_summary.txt')))
  ll <- logLik(fit); nbshape <- getME(fit,'glmer.nb.theta')
  g <- fit@optinfo$derivs$gradient; h <- fit@optinfo$derivs$Hessian
  hev <- eigen(h,symmetric=TRUE,only.values=TRUE)$values
  sg <- tryCatch(solve(chol(h),g),error=function(e) rep(NA_real_,length(g)))
  conv <- fit@optinfo$conv$lme4$messages
  code <- fit@optinfo$conv$opt
  singular <- isSingular(fit,tol=1e-4)
  mu <- fitted(fit); pearson <- residuals(fit,type='pearson'); dev <- residuals(fit,type='deviance')
  set.seed(20260915)
  lo <- pnbinom(dat$KCNE1_count-1,mu=mu,size=nbshape)
  hi <- pnbinom(dat$KCNE1_count,mu=mu,size=nbshape)
  u <- lo+runif(nrow(dat))*(hi-lo)
  rq <- qnorm(pmin(pmax(u,1e-12),1-1e-12))
  record <- data.frame(model=name,n_libraries=nrow(dat),n_subjects=nlevels(dat$subject),
    nb_shape=nbshape,subject_intercept_variance=as.data.frame(VarCorr(fit))$vcov[1],
    logLik=as.numeric(ll),likelihood_parameter_df=attr(ll,'df'),AIC=AIC(fit),
    optimizer_code=paste(code,collapse=';'),convergence_message=if(length(conv))paste(conv,collapse=';')else'NONE',
    warning_count=length(warnings),singular=singular,min_hessian_eigenvalue=min(hev),
    max_abs_gradient=max(abs(g)),max_abs_scaled_gradient=max(abs(sg)),
    pearson_sum_squares=sum(pearson^2),nominal_residual_df=df.residual(fit),
    descriptive_pearson_ratio=sum(pearson^2)/df.residual(fit),
    observed_zeros=sum(dat$KCNE1_count==0),conditional_expected_zeros=sum(dnbinom(0,mu=mu,size=nbshape)))
  diags[[name]] <<- record
  tab(do.call(rbind,diags),'diagnostics.tsv')
  coefmat <- as.data.frame(coef(summary(fit)));coefmat$term <- rownames(coefmat)
  tab(coefmat,paste0(name,'_coefficients.tsv'))
  vc <- as.data.frame(as.matrix(vcov(fit)));vc$term <- rownames(vc)
  tab(vc,paste0(name,'_covariance.tsv'))
  res <- cbind(dat,fitted_count=mu,pearson_residual=pearson,deviance_residual=dev,
               conditional_randomized_quantile_residual=rq)
  tab(res,paste0(name,'_residuals.tsv'))
  pdf(out('figures',paste0(name,'_diagnostics.pdf')),width=8,height=7,family='Helvetica')
  par(mfrow=c(2,2),mar=c(4,4,2,1),mgp=c(2.4,.7,0),cex=.85)
  cols <- ifelse(dat$disease=='Control','#52677D','#AF644B')
  plot(log1p(mu),pearson,pch=16,col=cols,xlab='log(1 + conditional fitted count)',ylab='Pearson residual');abline(h=0,lty=2,col='grey50')
  plot(log1p(mu),dev,pch=16,col=cols,xlab='log(1 + conditional fitted count)',ylab='Deviance residual');abline(h=0,lty=2,col='grey50')
  qqnorm(rq,pch=16,col='#52677D',main='Conditional randomized quantile residuals',cex.main=.85);qqline(rq,col='#AF644B')
  boxplot(pearson~dat$cell_type,las=2,cex.axis=.65,ylab='Pearson residual',xlab='',col='#DCE3E8');abline(h=0,lty=2,col='grey50')
  dev.off()
  if(singular || length(conv) || any(code!=0) || any(!is.finite(fixef(fit))) || min(hev)<=0) {
    writeLines(paste('STOP: model diagnostic gate failed for',name),out('qa','STOP.txt'))
    stop('Diagnostic gate failed; saved fit and evidence. No optimizer retries.')
  }
  cat('PASS',name,'shape',nbshape,'random variance',record$subject_intercept_variance,'\n')
  fit
}
full <- fit_one(full_formula,d,'full')
reduced <- fit_one(reduced_formula,d,'reduced')
lrt <- anova(reduced,full,test='Chisq')
lrtt <- as.data.frame(lrt);lrtt$model <- rownames(lrtt);tab(lrtt,'omnibus.tsv')
contrast <- function(fit,vec,label,name) {
  beta <- sum(vec*fixef(fit));se <- sqrt(drop(t(vec)%*%as.matrix(vcov(fit))%*%vec))
  data.frame(model=name,contrast=label,beta=beta,SE=se,lower95=beta-qnorm(.975)*se,
    upper95=beta+qnorm(.975)*se,z=beta/se,P=2*pnorm(-abs(beta/se)),
    beta_log2=beta/log(2),lower95_log2=(beta-qnorm(.975)*se)/log(2),
    upper95_log2=(beta+qnorm(.975)*se)/log(2))
}
effect_vec <- function(state) {
  v <- setNames(rep(0,length(fixef(full))),names(fixef(full)));v['diseaseIPF'] <- 1
  if(state!='Macrophage')v[paste0('diseaseIPF:cell_type',state)] <- 1
  v
}
pairs <- combn(states,2,simplify=FALSE)
contrasts <- do.call(rbind,lapply(pairs,function(pair) contrast(full,effect_vec(pair[1])-effect_vec(pair[2]),paste(pair,collapse=' minus '),'full')))
contrasts$BH_six_pairwise <- p.adjust(contrasts$P,method='BH')
tab(contrasts,'all_six_contrasts.tsv')
target <- contrasts[contrasts$contrast=='Macrophage_Alveolar minus cMonocyte',setdiff(names(contrasts),'BH_six_pairwise')]
stopifnot(abs(target$beta-(-.9716089222))<1e-4,abs(target$SE-.1020165835)<1e-4,
          abs(lrt$Chisq[2]-93.0878257406)<.01)
paired <- fit_one(full_formula,p,'paired')
v <- setNames(rep(0,length(fixef(paired))),names(fixef(paired)))
v['diseaseIPF:cell_typeMacrophage_Alveolar'] <- 1
paired_target <- contrast(paired,v,'Macrophage_Alveolar minus cMonocyte','paired')
tab(rbind(target,paired_target),'primary_and_paired_contrast.tsv')
writeLines(c('TECHNICAL_PASS: same-input fit reproduced within prespecified tolerances.',
 'Three models fitted once; no optimizer retries; no voom rerun.',
 'Residual displays are conditional plug-in diagnostics, not independent goodness-of-fit tests.',
 'Pearson ratio is descriptive: nominal residual degrees of freedom do not capture mixed-model effective degrees of freedom.',
 'Technical reproducibility does not establish biological validity or resolve annotation, covariate, and external-validation limitations.'),out('qa','STATUS.txt'))
cat('\nCOMPLETED\n');print(rbind(target,paired_target));print(do.call(rbind,diags))
