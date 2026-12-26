#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(mice);library(rms)})
root<-normalizePath(".");indir<-file.path(root,"outputs","rq23_imputation_inputs");midir<-file.path(root,"outputs","rq2_ic_standardization_analysis","mi_objects");out<-file.path(root,"outputs","rq3_effect_modification_analysis","nonlinear_mi");dir.create(out,recursive=T,showWarnings=F)
domains<-c("ic_cognition_0_100","ic_psychological_0_100","ic_sensory_0_100","ic_locomotion_0_100");vital<-"ic_vitality_level_0_3";ageknots<-c(60,66,73,85)
readin<-function(s)read.csv(gzfile(file.path(indir,sprintf("rq23_mi_input_%s_v1.csv.gz",tolower(s)))),stringsAsFactors=F)
units<-list(CHARLS=readin("CHARLS"),ELSA=readin("ELSA"),HRS=readin("HRS"));sh<-readin("SHARE");for(cc in sort(unique(sh$country_code))){z<-sh[sh$country_code==cc,,drop=F];if(length(unique(z$wave))>=2)units[[paste0("SHARE_",cc)]]<-z}
lim<-Sys.getenv("RQ3_LIMIT_UNIT","");if(nzchar(lim))units<-units[names(units)==lim]
age_basis<-function(a){b<-rcspline.eval(a,knots=ageknots,inclx=T);colnames(b)<-paste0("age_rcs",seq_len(ncol(b)));b}
ic_basis<-function(x,k){b<-rcspline.eval(x,knots=k,inclx=T);colnames(b)<-paste0("icb",seq_len(ncol(b)));b}
target_w<-function(d){cell<-interaction(as.integer(round(d$age)),d$sex_male,drop=T);w<-1/as.numeric(table(cell)[cell]);w/sum(w)}
pool<-function(Q,U){m<-nrow(Q);q<-colMeans(Q);ub<-apply(U,c(1,2),mean);B<-cov(Q);list(q=q,T=ub+(1+1/m)*B,ubar=ub,B=B)}
prep<-function(raw,cp,k){d<-raw;for(v in domains)d[[v]]<-cp[[v]];d$ic_vitality_0_100<-as.numeric(as.character(cp[[vital]]))*100/3;d$ic<-rowMeans(d[,c(domains,"ic_vitality_0_100")]);d<-cbind(d,age_basis(d$age),ic_basis(d$ic,k));d$wave_f<-factor(d$wave,levels=sort(unique(d$wave)));d$analysis_w<-ave(d$rq23_analysis_weight_mean1,d$wave,FUN=function(x)x/mean(x));d}
fitmod<-function(d){rhs<-paste("wave_f*(icb1+icb2) +",paste(colnames(age_basis(d$age)),collapse=" + "),"+ sex_male");suppressWarnings(glm(as.formula(paste("adl5_limitation_free~",rhs)),d,family=binomial(),weights=analysis_w,x=T,y=T,control=glm.control(maxit=120,epsilon=1e-8)))}
design<-function(fit,d,wv,x,k){nd<-d;nd$wave_f<-factor(wv,levels=levels(d$wave_f));bb<-ic_basis(rep(x,nrow(d)),k);nd$icb1<-bb[,1];nd$icb2<-bb[,2];model.matrix(delete.response(terms(fit)),nd,contrasts.arg=fit$contrasts)}
pred_if<-function(fit,d,wv,x,k,tw,bif){X<-design(fit,d,wv,x,k);p<-plogis(drop(X%*%coef(fit)));g<-colSums(X*(tw*p*(1-p)));list(q=sum(tw*p),IF=drop(bif%*%g))}

for(key in names(units)){
 raw<-units[[key]];imp<-readRDS(file.path(midir,paste0(tolower(key),"_mids.rds")));waves<-sort(unique(raw$wave));e<-waves[1];l<-tail(waves,1)
 cp1<-complete(imp,1);tmp<-raw;for(v in domains)tmp[[v]]<-cp1[[v]];tmp$vit<-as.numeric(as.character(cp1[[vital]]))*100/3;tmp$ic<-rowMeans(tmp[,c(domains,"vit")]);k<-as.numeric(quantile(tmp$ic,c(.10,.50,.90),names=F));qe<-quantile(tmp$ic[tmp$wave==e],c(.05,.95),names=F);ql<-quantile(tmp$ic[tmp$wave==l],c(.05,.95),names=F);support<-c(lower=max(qe[1],ql[1]),upper=min(qe[2],ql[2]));stopifnot(support[1]<support[2],length(unique(k))==3)
 grid<-seq(support[1],support[2],length.out=31);anchors<-seq(20,90,10);anchors<-anchors[anchors-10>=support[1]&anchors<=support[2]]
 m<-imp$m;K<-length(grid);A<-length(anchors);Qcurve<-array(NA_real_,c(m,K,2));Ucurve<-array(NA_real_,c(2,2,m,K));Qlocal<-array(NA_real_,c(m,A,2));Ulocal<-array(NA_real_,c(2,2,m,A));Qint<-matrix(NA_real_,m,2);Uint<-array(NA_real_,c(2,2,m));dg<-list()
 for(ii in seq_len(m)){
  d<-prep(raw,complete(imp,ii),k);tw<-target_w(d);fit<-fitmod(d);X<-fit$x;mu<-fitted(fit);pw<-fit$prior.weights;Hi<-solve(crossprod(X,X*(pw*mu*(1-mu))));sg<-rowsum(X*(pw*(fit$y-mu)),as.character(d$person_id),reorder=F);G<-nrow(sg);n<-nrow(d);p<-length(coef(fit));hc1<-(G/(G-1))*((n-1)/(n-p));bif<-sg%*%t(Hi);Vb<-hc1*Hi%*%crossprod(sg)%*%Hi
  for(j in seq_along(grid)){pe<-pred_if(fit,d,e,grid[j],k,tw,bif);pl<-pred_if(fit,d,l,grid[j],k,tw,bif);Qcurve[ii,j,]<-c(pe$q,pl$q);Ucurve[,,ii,j]<-hc1*crossprod(cbind(pe$IF,pl$IF))}
  for(j in seq_along(anchors)){hi<-anchors[j];eeh<-pred_if(fit,d,e,hi,k,tw,bif);eel<-pred_if(fit,d,e,hi-10,k,tw,bif);llh<-pred_if(fit,d,l,hi,k,tw,bif);lll<-pred_if(fit,d,l,hi-10,k,tw,bif);Qlocal[ii,j,]<-c(eel$q-eeh$q,lll$q-llh$q);Ulocal[,,ii,j]<-hc1*crossprod(cbind(eel$IF-eeh$IF,lll$IF-llh$IF))}
  nm<-names(coef(fit));jj<-match(c(paste0("wave_f",l,":icb1"),paste0("wave_f",l,":icb2")),nm);if(anyNA(jj))jj<-match(c(paste0("icb1:wave_f",l),paste0("icb2:wave_f",l)),nm);stopifnot(!anyNA(jj));Qint[ii,]<-coef(fit)[jj];Uint[,,ii]<-Vb[jj,jj]
  dg[[ii]]<-data.frame(imputation=ii,converged=fit$converged,rank=fit$rank,ncoef=p,min_fitted=min(mu),max_fitted=max(mu))
 }
 curves<-list();for(j in seq_along(grid)){po<-pool(Qcurve[,j,],Ucurve[,,,j]);L<-rbind(earliest=c(1,0),latest=c(0,1),wave_difference=c(-1,1));est<-drop(L%*%po$q);se<-sqrt(diag(L%*%po$T%*%t(L)));curves[[j]]<-data.frame(ic=grid[j],earliest_probability=est[1],earliest_lcl=est[1]-1.96*se[1],earliest_ucl=est[1]+1.96*se[1],latest_probability=est[2],latest_lcl=est[2]-1.96*se[2],latest_ucl=est[2]+1.96*se[2],wave_difference=est[3],difference_lcl=est[3]-1.96*se[3],difference_ucl=est[3]+1.96*se[3])}
 local<-list();for(j in seq_along(anchors)){po<-pool(Qlocal[,j,],Ulocal[,,,j]);L<-rbind(earliest=c(1,0),latest=c(0,1),change=c(-1,1));est<-drop(L%*%po$q);se<-sqrt(diag(L%*%po$T%*%t(L)));local[[j]]<-data.frame(ic_high=anchors[j],ic_low=anchors[j]-10,earliest_penalty=est[1],earliest_lcl=est[1]-1.96*se[1],earliest_ucl=est[1]+1.96*se[1],latest_penalty=est[2],latest_lcl=est[2]-1.96*se[2],latest_ucl=est[2]+1.96*se[2],penalty_change=est[3],change_se=se[3],change_lcl=est[3]-1.96*se[3],change_ucl=est[3]+1.96*se[3],change_p=2*pnorm(-abs(est[3]/se[3])))}
 pi<-pool(Qint,Uint);wald<-drop(t(pi$q)%*%solve(pi$T,pi$q));itest<-data.frame(wald_chisq=wald,df=2,p_value=pchisq(wald,2,lower.tail=F),interaction_b1=pi$q[1],interaction_b2=pi$q[2])
 dg<-do.call(rbind,dg);stopifnot(all(dg$converged),all(dg$rank==dg$ncoef));meta<-data.frame(unit=key,study=raw$study[1],country_code=raw$country_code[1],country_name=raw$country_name[1],n=nrow(raw),participants=length(unique(raw$person_id)),earliest_wave=e,latest_wave=l,knot1=k[1],knot2=k[2],knot3=k[3],support_lower=support[1],support_upper=support[2])
 saveRDS(list(meta=meta,curves=do.call(rbind,curves),local=do.call(rbind,local),interaction=itest,diagnostics=dg),file.path(out,paste0(tolower(key),"_nonlinear_mi.rds")),compress="xz");message(key," complete")
}
