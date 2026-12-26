suppressPackageStartupMessages(library(splines))
outdir<-'outputs/results7_social_composition_analysis'
d<-read.csv(gzfile('work/results7_social_composition_input.csv.gz'),stringsAsFactors=FALSE)
d$unit<-ifelse(d$study=='SHARE',paste0('SHARE-',d$country_code),d$study);d<-d[complete.cases(d[,c('education_level_3','married_or_partnered')]),]
d$person_cluster<-interaction(d$unit,d$person_id,drop=TRUE)
models<-c('M0 age and sex','M1 education','M2 partner','M3 education and partner')
fitone<-function(x,model){
 rhs<-'wave_f+ns(age,knots=c(66,73),Boundary.knots=c(60,85))+sex_male';if(model%in%c(models[2],models[4]))rhs<-paste(rhs,'+education_f');if(model%in%c(models[3],models[4]))rhs<-paste(rhs,'+partner_f')
 fit<-glm(as.formula(paste('adl5_limitation_free~',rhs)),x,family=binomial(),weights=analysis_weight,x=TRUE,y=TRUE)
 ee<-min(x$wave);ll<-max(x$wave);ndl<-x;ndl$wave_f<-factor(ll,levels=levels(x$wave_f));nde<-x;nde$wave_f<-factor(ee,levels=levels(x$wave_f));
 Xl<-model.matrix(delete.response(terms(fit)),ndl,contrasts.arg=fit$contrasts)[,names(coef(fit)),drop=FALSE];Xe<-model.matrix(delete.response(terms(fit)),nde,contrasts.arg=fit$contrasts)[,names(coef(fit)),drop=FALSE];b<-coef(fit);pl<-plogis(drop(Xl%*%b));pe<-plogis(drop(Xe%*%b));
 a<-pmin(89,pmax(60,round(x$age)));cell<-interaction(a,x$sex_male,drop=TRUE);tw<-1/as.numeric(table(cell)[cell]);tw<-tw/sum(tw);q<-sum(tw*(pl-pe));g<-colSums(Xl*(tw*pl*(1-pl)))-colSums(Xe*(tw*pe*(1-pe)))
 X<-fit$x;mu<-fitted(fit);pw<-fit$prior.weights;Hi<-solve(crossprod(X,X*(pw*mu*(1-mu))));sg<-rowsum(X*(pw*(fit$y-mu)),as.character(x$person_cluster),reorder=FALSE);G<-nrow(sg);n<-nrow(x);p<-length(b);V<-(G/(G-1))*((n-1)/(n-p))*Hi%*%crossprod(sg)%*%Hi;se<-sqrt(drop(t(g)%*%V%*%g));c(q=q,se=se,lcl=q-1.96*se,ucl=q+1.96*se)
}
ans<-list()
for(u in sort(unique(d$unit))){x<-d[d$unit==u,];x$wave_f<-factor(x$wave,levels=sort(unique(x$wave)));x$education_f<-factor(x$education_level_3,levels=1:3);x$partner_f<-factor(x$married_or_partnered,levels=0:1);x$analysis_weight<-ave(x$rq1_analysis_weight_mean1,x$wave,FUN=function(z)z/mean(z));for(m in models){z<-fitone(x,m);ans[[length(ans)+1]]<-data.frame(unit=u,study=x$study[1],country_name=x$country_name[1],n=nrow(x),participants=length(unique(x$person_id)),model=m,t(z))}}
write.csv(do.call(rbind,ans),file.path(outdir,'results7_complete_case_sensitivity.csv'),row.names=FALSE)
