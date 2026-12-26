args<-commandArgs(trailingOnly=TRUE); target<-args[1]; cor_type<-if(length(args)>=2)args[2] else "exchangeable"
suppressPackageStartupMessages({library(geepack);library(splines)})
d<-read.csv(gzfile("work/rq1_main_slim.csv.gz"),stringsAsFactors=FALSE);x<-d[d$study==target,]
x$wave_f<-factor(x$wave,levels=sort(unique(x$wave)));x$w<-ave(x$rq1_analysis_weight,x$wave,FUN=function(z)z/mean(z));x<-x[order(x$person_id,x$wave),];x$idnum<-as.integer(factor(x$person_id))
fit<-geeglm(adl5_limitation_free~wave_f+ns(age,knots=c(66,73),Boundary.knots=c(60,85))+sex_male,id=idnum,waves=wave,data=x,weights=w,family=binomial(),corstr=cor_type,std.err="san.se")
b<-coef(fit);V<-vcov(fit);waves<-levels(x$wave_f);grid<-expand.grid(age=60:89,sex_male=c(0,1))
calc<-function(wv){nd<-grid;nd$wave_f<-factor(wv,levels=waves);X<-model.matrix(delete.response(terms(fit)),nd);X<-X[,names(b),drop=FALSE];p<-plogis(X%*%b);list(p=mean(p),g=colMeans(X*as.vector(p*(1-p))))}
a<-calc(waves[1]);z<-calc(tail(waves,1));g<-z$g-a$g;se<-sqrt(drop(t(g)%*%V%*%g));q<-z$p-a$p
alpha_out<-if(length(fit$geese$alpha))fit$geese$alpha else NA_real_
res<-data.frame(unit=target,study=target,country_name=x$country_name[1],corstr=cor_type,n=nrow(x),participants=length(unique(x$person_id)),alpha=alpha_out,converged=fit$geese$error==0,reference_wave=waves[1],latest_wave=tail(waves,1),prob_ref=a$p,prob_later=z$p,difference=q,se=se,lcl=q-1.96*se,ucl=q+1.96*se)
write.csv(res,paste0("work/gee_",cor_type,"_",target,".csv"),row.names=FALSE)
