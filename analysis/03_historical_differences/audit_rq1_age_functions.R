suppressPackageStartupMessages(library(splines))
d <- read.csv(gzfile("work/rq1_main_slim.csv.gz"), stringsAsFactors=FALSE)
d$unit <- ifelse(d$study=="SHARE",paste0("SHARE-",d$country_code),d$study)
d$analysis_weight <- ave(d$rq1_analysis_weight_mean1, interaction(d$unit,d$wave), FUN=function(z)z/mean(z))
d$age_group5 <- cut(d$age, breaks=c(60,65,70,75,80,85,90), right=FALSE, include.lowest=TRUE)
grid <- expand.grid(age=60:89,sex_male=c(0,1)); grid$age_group5 <- cut(grid$age,breaks=c(60,65,70,75,80,85,90),right=FALSE,include.lowest=TRUE)
forms <- list(
  rcs4=adl5_limitation_free~wave_f+ns(age,knots=c(66,73),Boundary.knots=c(60,85))+sex_male,
  rcs3=adl5_limitation_free~wave_f+ns(age,knots=69,Boundary.knots=c(61,82))+sex_male,
  linear=adl5_limitation_free~wave_f+age+sex_male,
  quadratic=adl5_limitation_free~wave_f+age+I(age^2)+sex_male,
  age_group5=adl5_limitation_free~wave_f+age_group5+sex_male)
ans <- list()
for(u in sort(unique(d$unit))){
 x<-d[d$unit==u,]; waves<-sort(unique(x$wave)); x$wave_f<-factor(x$wave,levels=waves)
 for(nm in names(forms)){
  fit<-glm(forms[[nm]],data=x,weights=analysis_weight,family=quasibinomial())
  probs<-sapply(c(waves[1],tail(waves,1)),function(w){nd<-grid;nd$wave_f<-factor(w,levels=waves);mean(predict(fit,newdata=nd,type="response"))})
  ans[[length(ans)+1]]<-data.frame(unit=u,age_function=nm,reference_wave=waves[1],latest_wave=tail(waves,1),difference=probs[2]-probs[1])
 }
}
z<-do.call(rbind,ans)
write.csv(z,"outputs/rq1_phenomenon_analysis/audit_age_function_sensitivity.csv",row.names=FALSE)
