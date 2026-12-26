#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(mice); library(rms)})

root <- normalizePath(".")
input_dir <- file.path(root, "outputs", "rq23_imputation_inputs")
mi_dir <- file.path(root, "outputs", "rq2_ic_standardization_analysis", "mi_objects")
out_dir <- file.path(root, "outputs", "rq3_effect_modification_analysis")
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)
domains <- c("ic_cognition_0_100", "ic_psychological_0_100", "ic_sensory_0_100", "ic_locomotion_0_100")
vital <- "ic_vitality_level_0_3"; knots <- c(60,66,73,85)

read_input <- function(study) read.csv(gzfile(file.path(input_dir, sprintf("rq23_mi_input_%s_v1.csv.gz",tolower(study)))), stringsAsFactors=FALSE)
units <- list(CHARLS=read_input("CHARLS"), ELSA=read_input("ELSA"), HRS=read_input("HRS"))
sh <- read_input("SHARE")
for(cc in sort(unique(sh$country_code))) {z<-sh[sh$country_code==cc,,drop=FALSE]; if(length(unique(z$wave))>=2) units[[paste0("SHARE_",cc)]]<-z}

age_basis <- function(age) {b<-rcspline.eval(age,knots=knots,inclx=TRUE);colnames(b)<-paste0("age_rcs",seq_len(ncol(b)));b}
prep <- function(raw, completed) {
  d <- raw
  for(v in domains) d[[v]] <- completed[[v]]
  d[[vital]] <- as.numeric(as.character(completed[[vital]]))
  d$ic_vitality_0_100 <- d[[vital]] * 100/3
  d$ic_composite_0_100 <- rowMeans(d[,c(domains,"ic_vitality_0_100")])
  d$ic_composite_10 <- d$ic_composite_0_100/10
  d <- cbind(d,age_basis(d$age)); d$wave_f<-factor(d$wave,levels=sort(unique(d$wave)))
  d$analysis_w<-ave(d$rq23_analysis_weight_mean1,d$wave,FUN=function(x)x/mean(x))
  d
}
fit_model <- function(d) {
  rhs <- paste("wave_f * ic_composite_10 +",paste(colnames(age_basis(d$age)),collapse=" + "),"+ sex_male")
  suppressWarnings(glm(as.formula(paste("adl5_limitation_free ~",rhs)),data=d,family=binomial(),weights=analysis_w,x=TRUE,y=TRUE,
                       control=glm.control(maxit=100,epsilon=1e-8)))
}
target_w <- function(d) {cell<-interaction(pmin(89L,pmax(60L,as.integer(round(d$age)))),d$sex_male,drop=TRUE);w<-1/as.numeric(table(cell)[cell]);w/sum(w)}
design <- function(fit,d,wave,ic10) {nd<-d;nd$wave_f<-factor(wave,levels=levels(d$wave_f));nd$ic_composite_10<-ic10;model.matrix(delete.response(terms(fit)),nd,contrasts.arg=fit$contrasts)}

penalty_pair_if <- function(fit,d,earliest,latest,tw) {
  # Compare each target record with a 10-point lower composite IC. Composite IC
  # is sufficiently above 10 in the frozen sample; support is audited separately.
  eligible <- d$ic_composite_0_100 >= 10
  tw[!eligible] <- 0; tw <- tw/sum(tw)
  hi <- d$ic_composite_10; lo <- hi-1
  calc <- function(wv) {
    xh<-design(fit,d,wv,hi);xl<-design(fit,d,wv,lo);b<-coef(fit)
    ph<-plogis(drop(xh%*%b));pl<-plogis(drop(xl%*%b))
    q<-sum(tw*(pl-ph))
    g<-colSums(xl*(tw*pl*(1-pl)))-colSums(xh*(tw*ph*(1-ph)))
    list(q=q,g=g,p_high=sum(tw*ph),p_low=sum(tw*pl))
  }
  e<-calc(earliest);l<-calc(latest)
  X<-fit$x;mu<-fitted(fit);pw<-fit$prior.weights
  Hi<-solve(crossprod(X,X*(pw*mu*(1-mu))))
  sg<-rowsum(X*(pw*(fit$y-mu)),as.character(d$person_id),reorder=FALSE)
  bif<-sg%*%t(Hi); IF<-cbind(earliest=drop(bif%*%e$g),latest=drop(bif%*%l$g))
  G<-nrow(sg);n<-nrow(d);p<-length(coef(fit));hc1<-(G/(G-1))*((n-1)/(n-p))
  Vb<-hc1*Hi%*%crossprod(sg)%*%Hi
  list(q=c(earliest=e$q,latest=l$q),IF=IF,hc1=hc1,Vb=Vb,
       probs=c(earliest_high=e$p_high,earliest_low=e$p_low,latest_high=l$p_high,latest_low=l$p_low))
}
pool <- function(Q,U) {q<-colMeans(Q);ubar<-apply(U,c(1,2),mean);B<-cov(Q);T<-ubar+(1+1/nrow(Q))*B;list(q=q,T=T,ubar=ubar,B=B)}

all_summary<-list(); all_imp<-list(); all_diag<-list(); all_support<-list()
limit_unit<-Sys.getenv("RQ3_LIMIT_UNIT","");if(nzchar(limit_unit))units<-units[names(units)==limit_unit]
for(key in names(units)) {
  message("Starting ",key)
  raw<-units[[key]]; imp<-readRDS(file.path(mi_dir,paste0(tolower(key),"_mids.rds"))); m<-imp$m
  waves<-sort(unique(raw$wave));e<-waves[1];l<-waves[length(waves)]
  Q<-matrix(NA_real_,m,2,dimnames=list(NULL,c("earliest_penalty","latest_penalty")))
  U<-array(NA_real_,c(2,2,m)); interaction_q<-interaction_u<-numeric(m); probs<-matrix(NA_real_,m,4)
  diags<-list(); supports<-list()
  for(i in seq_len(m)) {
    d<-prep(raw,complete(imp,i));tw<-target_w(d);fit<-fit_model(d);z<-penalty_pair_if(fit,d,e,l,tw)
    Q[i,]<-z$q;U[,,i]<-z$hc1*crossprod(z$IF);probs[i,]<-z$probs
    intname<-paste0("wave_f",l,":ic_composite_10")
    if(!intname %in% names(coef(fit))) intname<-paste0("ic_composite_10:wave_f",l)
    j<-match(intname,names(coef(fit)));interaction_q[i]<-coef(fit)[j];interaction_u[i]<-z$Vb[j,j]
    diags[[i]]<-data.frame(imputation=i,converged=fit$converged,rank=fit$rank,ncoef=length(coef(fit)),min_fitted=min(fitted(fit)),max_fitted=max(fitted(fit)))
    supports[[i]]<-data.frame(imputation=i,min_composite=min(d$ic_composite_0_100),p01=quantile(d$ic_composite_0_100,.01),mean=mean(d$ic_composite_0_100),p99=quantile(d$ic_composite_0_100,.99),max_composite=max(d$ic_composite_0_100),below_10=sum(d$ic_composite_0_100<10),below_10_fraction=mean(d$ic_composite_0_100<10))
  }
  po<-pool(Q,U); L<-rbind(earliest=c(1,0),latest=c(0,1),change=c(-1,1)); est<-drop(L%*%po$q); V<-L%*%po$T%*%t(L);se<-sqrt(diag(V))
  iq<-mean(interaction_q);iu<-mean(interaction_u);ib<-var(interaction_q);it<-iu+(1+1/m)*ib;ise<-sqrt(it)
  summ<-data.frame(unit=key,study=raw$study[1],country_code=raw$country_code[1],country_name=raw$country_name[1],n=nrow(raw),participants=length(unique(raw$person_id)),earliest_wave=e,latest_wave=l,
    earliest_penalty=est[1],earliest_se=se[1],earliest_lcl=est[1]-1.96*se[1],earliest_ucl=est[1]+1.96*se[1],
    latest_penalty=est[2],latest_se=se[2],latest_lcl=est[2]-1.96*se[2],latest_ucl=est[2]+1.96*se[2],
    penalty_change=est[3],change_se=se[3],change_lcl=est[3]-1.96*se[3],change_ucl=est[3]+1.96*se[3],
    logit_interaction=iq,logit_interaction_se=ise,logit_interaction_lcl=iq-1.96*ise,logit_interaction_ucl=iq+1.96*ise,logit_interaction_p=2*pnorm(-abs(iq/ise)))
  all_summary[[key]]<-summ
  all_imp[[key]]<-data.frame(unit=key,imputation=seq_len(m),earliest_penalty=Q[,1],latest_penalty=Q[,2],penalty_change=Q[,2]-Q[,1],probs)
  dg<-do.call(rbind,diags);dg$unit<-key;all_diag[[key]]<-dg
  sp<-do.call(rbind,supports);sp$unit<-key;all_support[[key]]<-sp
  saveRDS(list(summary=summ,imputation=all_imp[[key]],diagnostics=dg,support=sp),file.path(out_dir,paste0(tolower(key),"_rq3_composite.rds")),compress="xz")
  message(key," complete")
}
ans<-do.call(rbind,all_summary);ans$change_p<-2*pnorm(-abs(ans$penalty_change/ans$change_se));ans$change_p_fdr<-p.adjust(ans$change_p,"BH");ans$logit_interaction_p_fdr<-p.adjust(ans$logit_interaction_p,"BH")
write.csv(ans,file.path(out_dir,"rq3_composite_primary.csv"),row.names=FALSE)
write.csv(do.call(rbind,all_imp),file.path(out_dir,"rq3_composite_imputation_estimates.csv"),row.names=FALSE)
write.csv(do.call(rbind,all_diag),file.path(out_dir,"rq3_composite_model_diagnostics.csv"),row.names=FALSE)
write.csv(do.call(rbind,all_support),file.path(out_dir,"rq3_composite_support_audit.csv"),row.names=FALSE)
if(!nzchar(limit_unit))stopifnot(nrow(ans)==21,all(do.call(rbind,all_diag)$converged),all(do.call(rbind,all_diag)$rank==do.call(rbind,all_diag)$ncoef))
message("RQ3 composite primary analysis complete")
