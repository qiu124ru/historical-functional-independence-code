#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(rms))
root <- normalizePath(".")
indir <- file.path(root, "outputs", "rq23_imputation_inputs")
outdir <- file.path(root, "outputs", "rq2_ic_standardization_analysis")
domains <- c("ic_cognition_0_100", "ic_psychological_0_100", "ic_sensory_0_100", "ic_locomotion_0_100")
vital <- "ic_vitality_level_0_3"; knots <- c(60,66,73,85)
nonlinear <- Sys.getenv("RQ2_NONLINEAR", "0") == "1"

read_cc <- function(study) read.csv(gzfile(file.path(indir, sprintf("rq23_complete_case_%s_v1.csv.gz", tolower(study)))), stringsAsFactors=FALSE)
units <- list(CHARLS=read_cc("CHARLS"), ELSA=read_cc("ELSA"), HRS=read_cc("HRS"))
sh <- read_cc("SHARE")
for (cc in sort(unique(sh$country_code))) {
  z <- sh[sh$country_code==cc,,drop=FALSE]
  if (length(unique(z$wave))>=2) units[[paste0("SHARE_",cc)]] <- z
}

age_basis <- function(age) {b<-rcspline.eval(age,knots=knots,inclx=TRUE); colnames(b)<-paste0("age_rcs",seq_len(ncol(b))); b}
prep <- function(d) {
  d <- cbind(d, age_basis(d$age)); d$wave_f <- factor(d$wave,levels=sort(unique(d$wave)))
  d[[vital]] <- factor(d[[vital]],levels=0:3)
  if (nonlinear) for (v in domains) {
    kv <- unique(as.numeric(quantile(d[[v]], c(.1,.5,.9), na.rm=TRUE, names=FALSE)))
    if (length(kv) < 3) kv <- unique(as.numeric(quantile(d[[v]], c(.05,.35,.65,.95), na.rm=TRUE, names=FALSE)))
    bb <- rcspline.eval(d[[v]], knots=kv, inclx=TRUE)
    colnames(bb) <- paste0("nlin_", v, "_", seq_len(ncol(bb)))
    d <- cbind(d, bb)
  }
  d$analysis_w <- ave(d$rq23_analysis_weight_mean1,d$wave,FUN=function(x)x/mean(x)); d
}
fit_model <- function(d,adjusted=FALSE) {
  rhs <- paste("wave_f +",paste(colnames(age_basis(d$age)),collapse=" + "),"+ sex_male")
  if(adjusted && !nonlinear) rhs <- paste(rhs,"+",paste(sprintf("I(%s/10)",domains),collapse=" + "),"+",vital)
  if(adjusted && nonlinear) rhs <- paste(rhs,"+",paste(grep("^nlin_",names(d),value=TRUE),collapse=" + "),"+",vital)
  glm(as.formula(paste("adl5_limitation_free ~",rhs)),data=d,family=binomial(),weights=analysis_w,x=TRUE,y=TRUE,
      control=glm.control(maxit=80,epsilon=1e-8))
}
target_w <- function(d) {cell<-interaction(as.integer(round(d$age)),d$sex_male,drop=TRUE); w<-1/as.numeric(table(cell)[cell]);w/sum(w)}
design <- function(fit,d,wave) {nd<-d;nd$wave_f<-factor(wave,levels=levels(d$wave_f));model.matrix(delete.response(terms(fit)),nd,contrasts.arg=fit$contrasts)}
calc <- function(fit,d,e,l,tw) {
  xl<-design(fit,d,l);xe<-design(fit,d,e);b<-coef(fit);pl<-plogis(drop(xl%*%b));pe<-plogis(drop(xe%*%b))
  q<-sum(tw*(pl-pe));g<-colSums(xl*(tw*pl*(1-pl)))-colSums(xe*(tw*pe*(1-pe)))
  X<-fit$x;mu<-fitted(fit);pw<-fit$prior.weights;Hi<-solve(crossprod(X,X*(pw*mu*(1-mu))))
  sg<-rowsum(X*(pw*(fit$y-mu)),as.character(d$person_id),reorder=FALSE); bif<-sg%*%t(Hi);qif<-drop(bif%*%g)
  G<-nrow(sg);n<-nrow(d);p<-length(b);hc1<-(G/(G-1))*((n-1)/(n-p))
  list(q=q,qif=qif,hc1=hc1,conv=fit$converged,rank=fit$rank,p=length(b))
}
rows<-list()
for(key in names(units)) {
  d<-prep(units[[key]]);waves<-sort(unique(d$wave));e<-waves[1];l<-waves[length(waves)];tw<-target_w(d)
  fb<-fit_model(d,FALSE);fa<-fit_model(d,TRUE);ib<-calc(fb,d,e,l,tw);ia<-calc(fa,d,e,l,tw)
  vb<-ib$hc1*sum(ib$qif^2);va<-ia$hc1*sum(ia$qif^2);covba<-sqrt(ib$hc1*ia$hc1)*sum(ib$qif*ia$qif)
  ch<-ib$q-ia$q;vch<-vb+va-2*covba
  rows[[key]]<-data.frame(unit=key,study=d$study[1],country_name=d$country_name[1],n=nrow(d),participants=length(unique(d$person_id)),
    base_difference=ib$q,base_se=sqrt(vb),adjusted_difference=ia$q,adjusted_se=sqrt(va),
    signed_change_base_minus_adjusted=ch,change_se=sqrt(vch),magnitude_reduction=abs(ib$q)-abs(ia$q),
    base_converged=ib$conv,adjusted_converged=ia$conv,base_full_rank=ib$rank==ib$p,adjusted_full_rank=ia$rank==ia$p)
}
ans<-do.call(rbind,rows)
for(x in c("base","adjusted")) {ans[[paste0(x,"_lcl")]]<-ans[[paste0(x,"_difference")]]-1.96*ans[[paste0(x,"_se")]];ans[[paste0(x,"_ucl")]]<-ans[[paste0(x,"_difference")]]+1.96*ans[[paste0(x,"_se")]]}
ans$change_lcl<-ans$signed_change_base_minus_adjusted-1.96*ans$change_se;ans$change_ucl<-ans$signed_change_base_minus_adjusted+1.96*ans$change_se
stopifnot(nrow(ans)==21,all(ans$base_converged),all(ans$adjusted_converged),all(ans$base_full_rank),all(ans$adjusted_full_rank))
outfile <- if (nonlinear) "rq2_complete_case_nonlinear_ic_latest_vs_earliest.csv" else "rq2_complete_case_latest_vs_earliest.csv"
write.csv(ans,file.path(outdir,outfile),row.names=FALSE)
cat("complete-case units=",nrow(ans)," rows=",sum(ans$n),"\n",sep="")
