suppressPackageStartupMessages({library(splines);library(nnet);library(MASS)})
set.seed(20260913)
M <- as.integer(Sys.getenv('RESULTS7_M','20'))
outdir <- 'outputs/results7_social_composition_analysis'; dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
d0 <- read.csv(gzfile('work/results7_social_composition_input.csv.gz'),stringsAsFactors=FALSE)
d0$unit <- ifelse(d0$study=='SHARE',paste0('SHARE-',d0$country_code),d0$study)
d0$person_cluster <- interaction(d0$unit,d0$person_id,drop=TRUE)
d0$country_f <- factor(d0$country_code); d0$wave_f_study <- interaction(d0$study,d0$wave,drop=TRUE)
d0$log_weight <- log(d0$rq1_analysis_weight_mean1)
d0$partner_person_mean <- ave(d0$married_or_partnered,interaction(d0$study,d0$person_id),FUN=function(z)if(all(is.na(z)))NA_real_ else mean(z,na.rm=TRUE))
d0$partner_person_mean[is.na(d0$partner_person_mean)] <- ave(d0$married_or_partnered,d0$study,FUN=function(z)mean(z,na.rm=TRUE))[is.na(d0$partner_person_mean)]

education_fits <- list(); partner_fits <- list(); imp_audit <- list()
for(s in unique(d0$study)){
  z<-d0[d0$study==s,]
  z$wave_f<-factor(z$wave); z$country_local<-factor(z$country_code)
  fe <- education_level_3 ~ ns(age,df=3)+sex_male+wave_f+adl5_limitation_free+log_weight
  if(s=='SHARE') fe <- update(fe,.~.+country_local)
  education_fits[[s]] <- multinom(fe,data=z[!is.na(z$education_level_3),],trace=FALSE,Hess=TRUE,maxit=300)
  z$edu_init<-z$education_level_3; z$edu_init[is.na(z$edu_init)]<-median(z$education_level_3,na.rm=TRUE); z$edu_init<-factor(z$edu_init,levels=1:3)
  fp <- married_or_partnered ~ ns(age,df=3)+sex_male+wave_f+adl5_limitation_free+log_weight+edu_init+partner_person_mean
  if(s=='SHARE') fp <- update(fp,.~.+country_local)
  partner_fits[[s]] <- glm(fp,data=z[!is.na(z$married_or_partnered),],family=binomial(),x=TRUE)
  imp_audit[[s]]<-data.frame(study=s,n=nrow(z),education_missing=sum(is.na(z$education_level_3)),partner_missing=sum(is.na(z$married_or_partnered)),education_fit_converged=education_fits[[s]]$convergence==0,partner_fit_converged=partner_fits[[s]]$converged)
}
write.csv(do.call(rbind,imp_audit),file.path(outdir,'imputation_model_audit.csv'),row.names=FALSE)

draw_complete <- function(seed){
  set.seed(seed); d<-d0
  for(s in unique(d$study)){
    ii<-which(d$study==s); z<-d[ii,]; z$wave_f<-factor(z$wave,levels=sort(unique(d0$wave[d0$study==s]))); z$country_local<-factor(z$country_code,levels=levels(factor(d0$country_code[d0$study==s])))
    miss<-which(is.na(z$education_level_3)); fit<-education_fits[[s]]
    if(length(miss)){
      cf<-coef(fit); if(is.vector(cf))cf<-matrix(cf,nrow=1)
      b<-MASS::mvrnorm(1,c(t(cf)),vcov(fit)); B<-matrix(b,nrow=nrow(cf),byrow=TRUE)
      X<-model.matrix(delete.response(terms(fit)),z[miss,],contrasts.arg=fit$contrasts)
      eta<-X%*%t(B); ee<-exp(cbind(0,eta)-apply(cbind(0,eta),1,max)); pr<-ee/rowSums(ee)
      z$education_level_3[miss]<-apply(pr,1,function(p)sample(1:3,1,prob=p))
    }
    z$edu_init<-factor(z$education_level_3,levels=1:3)
    miss<-which(is.na(z$married_or_partnered)); fit<-partner_fits[[s]]
    if(length(miss)){
      b<-MASS::mvrnorm(1,coef(fit),vcov(fit)); X<-model.matrix(delete.response(terms(fit)),z[miss,],contrasts.arg=fit$contrasts)
      pr<-plogis(drop(X%*%b)); z$married_or_partnered[miss]<-rbinom(length(miss),1,pr)
    }
    d$education_level_3[ii]<-z$education_level_3; d$married_or_partnered[ii]<-z$married_or_partnered
  }
  d
}

fit_model <- function(x,model){
  rhs <- 'wave_f + ns(age,knots=c(66,73),Boundary.knots=c(60,85)) + sex_male'
  if(model %in% c('M1 education','M3 education and partner')) rhs<-paste(rhs,'+ education_f')
  if(model %in% c('M2 partner','M3 education and partner')) rhs<-paste(rhs,'+ partner_f')
  glm(as.formula(paste('adl5_limitation_free~',rhs)),x,family=binomial(),weights=analysis_weight,x=TRUE,y=TRUE,control=glm.control(maxit=100,epsilon=1e-9))
}

contrast_if <- function(fit,x,earliest,latest,tw){
  ndl<-x; ndl$wave_f<-factor(latest,levels=levels(x$wave_f)); nde<-x; nde$wave_f<-factor(earliest,levels=levels(x$wave_f))
  Xl<-model.matrix(delete.response(terms(fit)),ndl,contrasts.arg=fit$contrasts)[,names(coef(fit)),drop=FALSE]
  Xe<-model.matrix(delete.response(terms(fit)),nde,contrasts.arg=fit$contrasts)[,names(coef(fit)),drop=FALSE]
  b<-coef(fit); pl<-plogis(drop(Xl%*%b)); pe<-plogis(drop(Xe%*%b)); q<-sum(tw*(pl-pe))
  grad<-colSums(Xl*(tw*pl*(1-pl)))-colSums(Xe*(tw*pe*(1-pe)))
  X<-fit$x; mu<-fitted(fit); pw<-fit$prior.weights; H<-crossprod(X,X*(pw*mu*(1-mu))); Hi<-solve(H)
  score<-X*(pw*(fit$y-mu)); sg<-rowsum(score,as.character(x$person_cluster),reorder=FALSE); bif<-sg%*%t(Hi); qif<-drop(bif%*%grad)
  G<-nrow(sg);n<-nrow(x);p<-length(b); hc1<-(G/(G-1))*((n-1)/(n-p))
  list(q=q,qif=qif,hc1=hc1,early=sum(tw*pe),late=sum(tw*pl),converged=fit$converged,rank=fit$rank,ncoef=length(b))
}

models<-c('M0 age and sex','M1 education','M2 partner','M3 education and partner')
units<-sort(unique(d0$unit)); store<-setNames(lapply(units,function(u)list(Q=matrix(NA,M,4),U=array(NA,c(4,4,M)),prob=list(),diag=list())),units)
impdist<-list()
for(mi in seq_len(M)){
  message('imputation ',mi,'/',M); d<-draw_complete(20260913+mi)
  for(s in unique(d$study)) for(v in c('education_level_3','married_or_partnered')){
    miss<-d0$study==s & is.na(d0[[v]]); obs<-d0$study==s & !is.na(d0[[v]])
    lev<-if(v=='education_level_3')1:3 else 0:1
    for(k in lev) impdist[[length(impdist)+1]]<-data.frame(imputation=mi,study=s,variable=v,level=k,
      imputed_proportion=if(any(miss))mean(d[[v]][miss]==k) else NA_real_,observed_proportion=mean(d0[[v]][obs]==k),n_missing=sum(miss))
  }
  for(u in units){
    x<-d[d$unit==u,]; x$wave_f<-factor(x$wave,levels=sort(unique(x$wave)));x$education_f<-factor(x$education_level_3,levels=1:3);x$partner_f<-factor(x$married_or_partnered,levels=0:1)
    x$analysis_weight<-ave(x$rq1_analysis_weight_mean1,x$wave,FUN=function(z)z/mean(z)); a<-pmin(89,pmax(60,round(x$age)));cell<-interaction(a,x$sex_male,drop=TRUE);tw<-1/as.numeric(table(cell)[cell]);tw<-tw/sum(tw)
    ee<-min(x$wave);ll<-max(x$wave); rr<-lapply(models,function(m)contrast_if(fit_model(x,m),x,ee,ll,tw))
    store[[u]]$Q[mi,]<-sapply(rr,'[[','q'); IF<-do.call(cbind,lapply(rr,'[[','qif')); hc<-sqrt(sapply(rr,'[[','hc1'));store[[u]]$U[,,mi]<-crossprod(sweep(IF,2,hc,'*'))
    store[[u]]$prob[[mi]]<-data.frame(imputation=mi,model=models,earliest=sapply(rr,'[[','early'),latest=sapply(rr,'[[','late'))
    store[[u]]$diag[[mi]]<-data.frame(imputation=mi,model=models,converged=sapply(rr,'[[','converged'),rank=sapply(rr,'[[','rank'),ncoef=sapply(rr,'[[','ncoef'))
  }
}

summ<-list(); probs<-list(); diags<-list(); mi_values<-list()
for(u in units){
  s<-store[[u]]; qbar<-colMeans(s$Q); ubar<-apply(s$U,c(1,2),mean);B<-cov(s$Q);T<-ubar+(1+1/M)*B
  z0<-d0[d0$unit==u,];
  for(j in 1:4){
    L<-rep(0,4);L[j]<-1; se<-sqrt(drop(t(L)%*%T%*%L)); delta<-qbar[j]-qbar[1];Ld<-L;c0<-rep(0,4);c0[1]<-1;Ld<-L-c0;sed<-sqrt(max(0,drop(t(Ld)%*%T%*%Ld)))
    summ[[length(summ)+1]]<-data.frame(unit=u,study=z0$study[1],country_code=z0$country_code[1],country_name=z0$country_name[1],n=nrow(z0),participants=length(unique(z0$person_id)),earliest_wave=min(z0$wave),latest_wave=max(z0$wave),model=models[j],difference=qbar[j],se=se,lcl=qbar[j]-1.96*se,ucl=qbar[j]+1.96*se,change_vs_M0=delta,change_se=sed,change_lcl=delta-1.96*sed,change_ucl=delta+1.96*sed,magnitude_reduction=abs(qbar[1])-abs(qbar[j]))
  }
  p<-do.call(rbind,s$prob);p$unit<-u;probs[[u]]<-p; dg<-do.call(rbind,s$diag);dg$unit<-u;diags[[u]]<-dg
  mv<-as.data.frame(s$Q);names(mv)<-models;mv$imputation<-1:M;mv$unit<-u;mi_values[[u]]<-mv
}
write.csv(do.call(rbind,summ),file.path(outdir,'results7_model_contrasts.csv'),row.names=FALSE)
write.csv(do.call(rbind,probs),file.path(outdir,'results7_imputation_probabilities.csv'),row.names=FALSE)
write.csv(do.call(rbind,diags),file.path(outdir,'results7_model_diagnostics.csv'),row.names=FALSE)
write.csv(do.call(rbind,mi_values),file.path(outdir,'results7_imputation_contrasts.csv'),row.names=FALSE)
write.csv(do.call(rbind,impdist),file.path(outdir,'results7_imputed_distribution_audit.csv'),row.names=FALSE)
saveRDS(store,file.path(outdir,'results7_mi_model_objects.rds'),compress='xz')
