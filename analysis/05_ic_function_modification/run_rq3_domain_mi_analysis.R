#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(mice);library(rms)})
root<-normalizePath(".");indir<-file.path(root,"outputs","rq23_imputation_inputs");midir<-file.path(root,"outputs","rq2_ic_standardization_analysis","mi_objects");out<-file.path(root,"outputs","rq3_effect_modification_analysis");dir.create(out,recursive=T,showWarnings=F)
domains<-c(cognition="ic_cognition_0_100",psychological="ic_psychological_0_100",sensory="ic_sensory_0_100",locomotion="ic_locomotion_0_100",vitality="ic_vitality_level_0_3");knots<-c(60,66,73,85)
readin<-function(s)read.csv(gzfile(file.path(indir,sprintf("rq23_mi_input_%s_v1.csv.gz",tolower(s)))),stringsAsFactors=F)
units<-list(CHARLS=readin("CHARLS"),ELSA=readin("ELSA"),HRS=readin("HRS"));sh<-readin("SHARE");for(cc in sort(unique(sh$country_code))){z<-sh[sh$country_code==cc,,drop=F];if(length(unique(z$wave))>=2)units[[paste0("SHARE_",cc)]]<-z}
lim<-Sys.getenv("RQ3_LIMIT_UNIT","");if(nzchar(lim))units<-units[names(units)==lim]
ab<-function(a){b<-rcspline.eval(a,knots=knots,inclx=T);colnames(b)<-paste0("age_rcs",seq_len(ncol(b)));b}
twfun<-function(d){cell<-interaction(as.integer(round(d$age)),d$sex_male,drop=T);w<-1/as.numeric(table(cell)[cell]);w/sum(w)}
pool<-function(Q,U){q<-colMeans(Q);T<-apply(U,c(1,2),mean)+(1+1/nrow(Q))*cov(Q);list(q=q,T=T)}
res<-list();diagall<-list()
for(key in names(units)){
 raw<-units[[key]];imp<-readRDS(file.path(midir,paste0(tolower(key),"_mids.rds")));waves<-sort(unique(raw$wave));e<-waves[1];l<-tail(waves,1)
 for(dn in names(domains)){
  v<-domains[[dn]];Q<-matrix(NA_real_,imp$m,2);U<-array(NA_real_,c(2,2,imp$m));dg<-list()
  for(ii in seq_len(imp$m)){
   cp<-complete(imp,ii);d<-raw;d$x<-as.numeric(as.character(cp[[v]]));d<-cbind(d,ab(d$age));d$wave_f<-factor(d$wave,levels=waves);d$analysis_w<-ave(d$rq23_analysis_weight_mean1,d$wave,FUN=function(x)x/mean(x))
   if(dn=="vitality"){d$x_f<-factor(d$x,levels=0:3);rhs<-paste("wave_f*x_f +",paste(colnames(ab(d$age)),collapse=" + "),"+ sex_male")}else{d$x10<-d$x/10;rhs<-paste("wave_f*x10 +",paste(colnames(ab(d$age)),collapse=" + "),"+ sex_male")}
   fit<-suppressWarnings(glm(as.formula(paste("adl5_limitation_free~",rhs)),d,family=binomial(),weights=analysis_w,x=T,y=T,control=glm.control(maxit=100,epsilon=1e-8)))
   tw<-twfun(d);eligible<-if(dn=="vitality")d$x>=1 else d$x>=10;tw[!eligible]<-0;tw<-tw/sum(tw)
   calc<-function(wv){ndh<-d;ndl<-d;ndh$wave_f<-ndl$wave_f<-factor(wv,levels=waves);if(dn=="vitality"){ndh$x_f<-factor(d$x,levels=0:3);ndl$x_f<-factor(pmax(d$x-1,0),levels=0:3)}else{ndh$x10<-d$x/10;ndl$x10<-ndh$x10-1};xh<-model.matrix(delete.response(terms(fit)),ndh,contrasts.arg=fit$contrasts);xl<-model.matrix(delete.response(terms(fit)),ndl,contrasts.arg=fit$contrasts);b<-coef(fit);ph<-plogis(drop(xh%*%b));pl<-plogis(drop(xl%*%b));list(q=sum(tw*(pl-ph)),g=colSums(xl*(tw*pl*(1-pl)))-colSums(xh*(tw*ph*(1-ph))))}
   ze<-calc(e);zl<-calc(l);X<-fit$x;mu<-fitted(fit);pw<-fit$prior.weights;Hi<-solve(crossprod(X,X*(pw*mu*(1-mu))));sg<-rowsum(X*(pw*(fit$y-mu)),as.character(d$person_id),reorder=F);bi<-sg%*%t(Hi);IF<-cbind(drop(bi%*%ze$g),drop(bi%*%zl$g));G<-nrow(sg);n<-nrow(d);p<-length(coef(fit));hc1<-(G/(G-1))*((n-1)/(n-p));Q[ii,]<-c(ze$q,zl$q);U[,,ii]<-hc1*crossprod(IF);dg[[ii]]<-data.frame(imputation=ii,converged=fit$converged,rank=fit$rank,ncoef=p)
  }
  po<-pool(Q,U);L<-rbind(earliest=c(1,0),latest=c(0,1),change=c(-1,1));est<-drop(L%*%po$q);se<-sqrt(diag(L%*%po$T%*%t(L)))
  res[[paste(key,dn)]]<-data.frame(unit=key,study=raw$study[1],country_name=raw$country_name[1],domain=dn,n=nrow(raw),participants=length(unique(raw$person_id)),earliest_wave=e,latest_wave=l,earliest_penalty=est[1],earliest_lcl=est[1]-1.96*se[1],earliest_ucl=est[1]+1.96*se[1],latest_penalty=est[2],latest_lcl=est[2]-1.96*se[2],latest_ucl=est[2]+1.96*se[2],penalty_change=est[3],change_se=se[3],change_lcl=est[3]-1.96*se[3],change_ucl=est[3]+1.96*se[3])
  qd<-do.call(rbind,dg);qd$unit<-key;qd$domain<-dn;diagall[[paste(key,dn)]]<-qd
 }
 saveRDS(list(results=do.call(rbind,res[grepl(paste0("^",key," "),names(res))]),diagnostics=do.call(rbind,diagall[grepl(paste0("^",key," "),names(diagall))])),file.path(out,paste0(tolower(key),"_rq3_domains.rds")),compress="xz");message(key," complete")
}
if(length(units)>1){a<-do.call(rbind,res);a$change_p<-2*pnorm(-abs(a$penalty_change/a$change_se));a$change_p_fdr_all<-p.adjust(a$change_p,"BH");a$change_p_fdr_domain<-ave(a$change_p,a$domain,FUN=function(x)p.adjust(x,"BH"));write.csv(a,file.path(out,"rq3_domain_primary.csv"),row.names=F);write.csv(do.call(rbind,diagall),file.path(out,"rq3_domain_model_diagnostics.csv"),row.names=F)}
