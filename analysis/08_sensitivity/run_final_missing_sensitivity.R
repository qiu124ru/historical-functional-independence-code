suppressPackageStartupMessages(library(splines))
outdir <- "outputs/final_sensitivity_analysis"
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
d <- read.csv(gzfile("work/rq1_sensitivity_slim.csv.gz"), stringsAsFactors=FALSE)
d$unit <- ifelse(d$study=="SHARE",paste0("SHARE-",d$country_code),d$study)

covid_waves <- list(CHARLS=1:5, ELSA=c(1,2,3,5,6,7,8,9), HRS=5:15,
                    MHAS=1:5, SHARE=c(1,2,4,5,6,7,8))
mask_wave <- function(dat,waves) mapply(function(s,w) w %in% waves[[s]],dat$study,dat$wave)
renorm <- function(x,col){w<-x[[col]];ave(w,interaction(x$unit,x$wave),FUN=function(z)z/mean(z))}

robust_fit <- function(x) {
  x$wave_f <- factor(x$wave,levels=sort(unique(x$wave)))
  x$w <- renorm(x,"rq1_analysis_weight")
  x <- x[order(x$person_id,x$wave),]
  fit <- glm(adl5_limitation_free~wave_f+ns(age,knots=c(66,73),Boundary.knots=c(60,85))+sex_male,
             data=x,weights=w,family=quasibinomial(),x=TRUE,y=TRUE)
  X<-fit$x;p<-fitted(fit);score<-X*as.vector(x$w*(fit$y-p));sg<-rowsum(score,x$person_id,reorder=FALSE)
  bread<-solve(crossprod(X,X*as.vector(x$w*p*(1-p))))
  G<-nrow(sg);n<-nrow(X);k<-ncol(X);V<-(G/(G-1))*((n-1)/(n-k))*bread%*%crossprod(sg)%*%bread
  list(fit=fit,b=coef(fit),V=V,x=x)
}

contrast <- function(obj,w1,w2){
  grid<-expand.grid(age=60:89,sex_male=c(0,1))
  calc<-function(wv){nd<-grid;nd$wave_f<-factor(wv,levels=levels(obj$x$wave_f));X<-model.matrix(delete.response(terms(obj$fit)),nd);X<-X[,names(obj$b),drop=FALSE];p<-plogis(X%*%obj$b);list(p=mean(p),g=colMeans(X*as.vector(p*(1-p))))}
  a<-calc(w1);z<-calc(w2);g<-z$g-a$g;se<-sqrt(drop(t(g)%*%obj$V%*%g));
  c(prob_ref=a$p,prob_later=z$p,difference=z$p-a$p,se=se,lcl=z$p-a$p-1.96*se,ucl=z$p-a$p+1.96*se)
}

run_set <- function(dat,name){
  ans<-list()
  for(u in sort(unique(dat$unit))){
    x<-dat[dat$unit==u,];wv<-sort(unique(x$wave));if(length(wv)<2)next
    o<-robust_fit(x);q<-contrast(o,wv[1],tail(wv,1))
    ans[[u]]<-data.frame(analysis=name,unit=u,study=x$study[1],country_name=x$country_name[1],n=nrow(x),participants=length(unique(x$person_id)),reference_wave=wv[1],latest_wave=tail(wv,1),t(q),converged=o$fit$converged,full_rank=o$fit$rank==length(coef(o$fit)))
  }
  do.call(rbind,ans)
}

eligible <- mask_wave(d,covid_waves) & d$age>=60 & d$age<=89 & !is.na(d$rq1_analysis_weight) & d$rq1_analysis_weight>0
record_date <- d[eligible & (is.na(d$post_march_2020_record) | d$post_march_2020_record!=1),]
ok <- names(which(tapply(record_date$wave[record_date$study=="SHARE"],record_date$country_code[record_date$study=="SHARE"],function(z)length(unique(z)))>=2))
record_date <- record_date[record_date$study!="SHARE" | as.character(record_date$country_code) %in% ok,]

hrs_no_proxy <- d[d$study=="HRS" & d$eligible_rq1_main==1 & !is.na(d$proxy_interview_source) & d$proxy_interview_source==0,]
res <- rbind(run_set(record_date,"exclude_post_march_2020_records"),run_set(hrs_no_proxy,"HRS_exclude_proxy_interviews"))
write.csv(res,file.path(outdir,"new_required_sensitivity_results.csv"),row.names=FALSE)
write.csv(data.frame(analysis=c("exclude_post_march_2020_records","HRS_exclude_proxy_interviews"),observations=c(nrow(record_date),nrow(hrs_no_proxy)),participants=c(length(unique(record_date$person_id)),length(unique(hrs_no_proxy$person_id)))),file.path(outdir,"new_required_sensitivity_sample_counts.csv"),row.names=FALSE)
if(any(!res$converged)|any(!res$full_rank)|any(res$difference<res$lcl)|any(res$difference>res$ucl))stop("Final sensitivity QA failed")
cat("completed",nrow(res),"unit-level sensitivity estimates\n")
