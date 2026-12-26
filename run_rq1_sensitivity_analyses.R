suppressPackageStartupMessages(library(splines))
outdir <- "outputs/rq1_phenomenon_analysis/sensitivity"
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
d <- read.csv(gzfile("work/rq1_sensitivity_slim.csv.gz"), stringsAsFactors=FALSE)
d$unit <- ifelse(d$study=="SHARE",paste0("SHARE-",d$country_code),d$study)

main_waves <- list(CHARLS=1:4, ELSA=c(1,2,3,5,6,7,8,9), HRS=5:14,
                   MHAS=1:5, SHARE=c(1,2,4,5,6,7))
covid_waves <- list(CHARLS=1:5, ELSA=c(1,2,3,5,6,7,8,9), HRS=5:15,
                    MHAS=1:5, SHARE=c(1,2,4,5,6,7,8))

renorm <- function(x, weight_col) {
  w <- x[[weight_col]]
  ave(w, interaction(x$unit,x$wave), FUN=function(z)z/mean(z))
}

mask_wave <- function(dat, waves) mapply(function(s,w) w %in% waves[[s]],dat$study,dat$wave)
main <- d[d$eligible_rq1_main==1,]
expanded <- d[d$eligible_rq1_expanded_50_89==1,]
covid <- d[mask_wave(d,covid_waves) & d$age>=60 & d$age<=89 & !is.na(d$rq1_analysis_weight) & d$rq1_analysis_weight>0,]
ok_share <- names(which(tapply(covid$wave[covid$study=="SHARE"], covid$country_code[covid$study=="SHARE"], function(z)length(unique(z)))>=2))
covid <- covid[covid$study!="SHARE" | as.character(covid$country_code) %in% ok_share,]
hrs_combined <- d[d$study=="HRS" & d$wave %in% main_waves$HRS & d$age>=60 & d$age<=89 & !is.na(d$weight_combined_residence) & d$weight_combined_residence>0,]

expected <- c(main=437590,expanded=620619,covid=499272,hrs_combined=130933)
actual <- c(main=nrow(main),expanded=nrow(expanded),covid=nrow(covid),hrs_combined=nrow(hrs_combined))
write.csv(data.frame(sample=names(actual),expected=expected,actual=actual,pass=actual==expected),file.path(outdir,"sample_count_validation.csv"),row.names=FALSE)
if(any(actual!=expected)) stop("Sensitivity sample count mismatch")

robust_fit <- function(x, age_min, age_max, weight_col, interaction_age=FALSE) {
  x$wave_f <- factor(x$wave,levels=sort(unique(x$wave)))
  x$w <- renorm(x,weight_col)
  x <- x[order(x$person_id,x$wave),]
  f <- if(interaction_age)
    adl5_limitation_free ~ wave_f * ns(age,knots=c(66,73),Boundary.knots=c(60,85)) + sex_male
  else adl5_limitation_free ~ wave_f + ns(age,knots=c(66,73),Boundary.knots=c(60,85)) + sex_male
  fit <- glm(f,data=x,weights=w,family=quasibinomial(),x=TRUE,y=TRUE)
  X<-fit$x;p<-fitted(fit);w<-x$w;b<-coef(fit)
  score<-X*as.vector(w*(fit$y-p)); sg<-rowsum(score,x$person_id,reorder=FALSE)
  bread<-solve(crossprod(X,X*as.vector(w*p*(1-p))))
  G<-nrow(sg);n<-nrow(X);k<-ncol(X);V<-(G/(G-1))*((n-1)/(n-k))*bread%*%crossprod(sg)%*%bread
  list(fit=fit,b=b,V=V,x=x,age_min=age_min,age_max=age_max)
}

contrast <- function(obj, wave1, wave2, ages=NULL) {
  if(is.null(ages)) grid<-expand.grid(age=obj$age_min:obj$age_max,sex_male=c(0,1))
  else grid<-expand.grid(age=ages,sex_male=c(0,1))
  calc<-function(wv){nd<-grid;nd$wave_f<-factor(wv,levels=levels(obj$x$wave_f));X<-model.matrix(delete.response(terms(obj$fit)),nd);X<-X[,names(obj$b),drop=FALSE];p<-plogis(X%*%obj$b);list(p=mean(p),g=colMeans(X*as.vector(p*(1-p))))}
  a<-calc(wave1);z<-calc(wave2);g<-z$g-a$g;se<-sqrt(drop(t(g)%*%obj$V%*%g));
  c(prob_ref=a$p,prob_later=z$p,difference=z$p-a$p,se=se,lcl=z$p-a$p-1.96*se,ucl=z$p-a$p+1.96*se)
}

run_sample <- function(dat,name,amin,amax,wcol) {
  ans<-list()
  for(u in sort(unique(dat$unit))){x<-dat[dat$unit==u,];obj<-robust_fit(x,amin,amax,wcol,FALSE);wv<-sort(unique(x$wave));q<-contrast(obj,wv[1],tail(wv,1));ans[[u]]<-data.frame(analysis=name,unit=u,study=x$study[1],country_name=x$country_name[1],n=nrow(x),participants=length(unique(x$person_id)),reference_wave=wv[1],latest_wave=tail(wv,1),t(q))}
  do.call(rbind,ans)
}

res <- rbind(run_sample(main,"primary",60,89,"rq1_analysis_weight"),
             run_sample(expanded,"expanded_50_89",50,89,"rq1_analysis_weight"),
             run_sample(covid,"covid_inclusive",60,89,"rq1_analysis_weight"),
             run_sample(hrs_combined,"hrs_combined_residence",60,89,"weight_combined_residence"))
write.csv(res,file.path(outdir,"sample_sensitivity_latest_vs_earliest.csv"),row.names=FALSE)

# Prespecified wave-by-age heterogeneity test and age-specific latest-wave contrasts.
int_diag<-list();int_est<-list()
for(u in sort(unique(main$unit))){x<-main[main$unit==u,];obj<-robust_fit(x,60,89,"rq1_analysis_weight",TRUE);b<-obj$b;V<-obj$V;ii<-grep("wave_f.*:ns\\(age",names(b));W<-drop(t(b[ii])%*%solve(V[ii,ii,drop=FALSE],b[ii]));p<-pchisq(W,length(ii),lower.tail=FALSE);int_diag[[u]]<-data.frame(unit=u,df=length(ii),wald=W,p=p)
 wv<-sort(unique(x$wave));for(a in c(60,70,80,89)){q<-contrast(obj,wv[1],tail(wv,1),a);int_est[[paste(u,a)]]<-data.frame(unit=u,age=a,reference_wave=wv[1],latest_wave=tail(wv,1),t(q))}
}
write.csv(do.call(rbind,int_diag),file.path(outdir,"wave_by_age_interaction_tests.csv"),row.names=FALSE)
write.csv(do.call(rbind,int_est),file.path(outdir,"wave_by_age_latest_contrasts.csv"),row.names=FALSE)

# Exchangeable weighted GEE sensitivity. Robust covariance is supplied by geeglm.
suppressPackageStartupMessages(library(geepack))
gee_ans<-list()
for(u in c("CHARLS","ELSA","HRS","MHAS")){x<-main[main$unit==u,];x$wave_f<-factor(x$wave,levels=sort(unique(x$wave)));x$w<-renorm(x,"rq1_analysis_weight");x<-x[order(x$person_id,x$wave),];fit<-geeglm(adl5_limitation_free~wave_f+ns(age,knots=c(66,73),Boundary.knots=c(60,85))+sex_male,id=person_id,waves=wave,data=x,weights=w,family=binomial(),corstr="exchangeable",std.err="san.se");obj<-list(fit=fit,b=coef(fit),V=vcov(fit),x=x,age_min=60,age_max=89);wv<-sort(unique(x$wave));q<-contrast(obj,wv[1],tail(wv,1));gee_ans[[u]]<-data.frame(unit=u,study=x$study[1],country_name=x$country_name[1],n=nrow(x),participants=length(unique(x$person_id)),alpha=fit$geese$alpha,converged=fit$geese$error==0,reference_wave=wv[1],latest_wave=tail(wv,1),t(q))}
write.csv(do.call(rbind,gee_ans),file.path(outdir,"gee_exchangeable_latest_vs_earliest.csv"),row.names=FALSE)
