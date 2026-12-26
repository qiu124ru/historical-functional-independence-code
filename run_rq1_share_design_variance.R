suppressPackageStartupMessages({library(survey);library(splines)})
options(survey.lonely.psu="adjust",survey.adjust.domain.lonely=TRUE)
d<-read.csv(gzfile("work/rq1_main_slim.csv.gz"),stringsAsFactors=FALSE);d<-d[d$study=="SHARE",];d$unit<-paste0("SHARE-",d$country_code)
ans<-list();audit<-list()
for(u in sort(unique(d$unit))){
 x<-d[d$unit==u,];x$wave_f<-factor(x$wave,levels=sort(unique(x$wave)));x$w<-ave(x$rq1_analysis_weight,x$wave,FUN=function(z)z/mean(z));x$stratum<-interaction(x$survey_stratum1,x$survey_stratum2,drop=TRUE);x$psu<-interaction(x$stratum,x$survey_psu,drop=TRUE)
 tab<-table(x$stratum,x$psu)>0;psu_per_stratum<-rowSums(tab);audit[[u]]<-data.frame(unit=u,strata=length(unique(x$stratum)),psus=length(unique(x$psu)),singleton_strata=sum(psu_per_stratum==1),observations=nrow(x))
 des<-svydesign(ids=~psu,strata=~stratum,weights=~w,data=x,nest=TRUE)
 fit<-svyglm(adl5_limitation_free~wave_f+ns(age,knots=c(66,73),Boundary.knots=c(60,85))+sex_male,design=des,family=quasibinomial())
 b<-coef(fit);V<-vcov(fit);waves<-levels(x$wave_f);grid<-expand.grid(age=60:89,sex_male=c(0,1))
 calc<-function(wv){nd<-grid;nd$wave_f<-factor(wv,levels=waves);X<-model.matrix(delete.response(terms(fit)),nd);X<-X[,names(b),drop=FALSE];p<-plogis(X%*%b);list(p=mean(p),g=colMeans(X*as.vector(p*(1-p))))}
 a<-calc(waves[1]);z<-calc(tail(waves,1));g<-z$g-a$g;se<-sqrt(drop(t(g)%*%V%*%g));q<-z$p-a$p
 ans[[u]]<-data.frame(unit=u,country_name=x$country_name[1],reference_wave=waves[1],latest_wave=tail(waves,1),difference=q,se=se,lcl=q-1.96*se,ucl=q+1.96*se)
}
write.csv(do.call(rbind,ans),"outputs/rq1_phenomenon_analysis/sensitivity/share_survey_design_latest_vs_earliest.csv",row.names=FALSE)
write.csv(do.call(rbind,audit),"outputs/rq1_phenomenon_analysis/sensitivity/share_survey_design_audit.csv",row.names=FALSE)
