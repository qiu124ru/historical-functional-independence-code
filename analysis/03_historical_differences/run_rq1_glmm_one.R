args<-commandArgs(trailingOnly=TRUE);target<-args[1]
suppressPackageStartupMessages({library(lme4);library(splines)})
d<-read.csv(gzfile("work/rq1_main_slim.csv.gz"),stringsAsFactors=FALSE);x<-d[d$study==target,]
x$wave_f<-factor(x$wave,levels=sort(unique(x$wave)));x$w<-ave(x$rq1_analysis_weight,x$wave,FUN=function(z)z/mean(z));x$idnum<-factor(x$person_id)
fit<-glmer(adl5_limitation_free~wave_f+ns(age,knots=c(66,73),Boundary.knots=c(60,85))+sex_male+(1|idnum),data=x,weights=w,family=binomial(),nAGQ=0,control=glmerControl(optimizer="bobyqa",calc.derivs=FALSE))
b<-fixef(fit);sdre<-sqrt(as.numeric(VarCorr(fit)$idnum));waves<-levels(x$wave_f);grid<-expand.grid(age=60:89,sex_male=c(0,1))
logistic_normal<-function(eta,sd) sapply(eta,function(e)integrate(function(z)plogis(e+sd*z)*dnorm(z),-7,7,rel.tol=1e-7)$value)
calc<-function(wv){nd<-grid;nd$wave_f<-factor(wv,levels=waves);X<-model.matrix(delete.response(terms(fit)),nd);mean(logistic_normal(drop(X[,names(b),drop=FALSE]%*%b),sdre))}
p0<-calc(waves[1]);p1<-calc(tail(waves,1));res<-data.frame(unit=target,n=nrow(x),participants=length(unique(x$person_id)),converged=!isSingular(fit,tol=1e-4),singular=isSingular(fit,tol=1e-4),random_intercept_sd=sdre,reference_wave=waves[1],latest_wave=tail(waves,1),prob_ref=p0,prob_later=p1,difference=p1-p0)
write.csv(res,paste0("work/glmm_",target,".csv"),row.names=FALSE)
