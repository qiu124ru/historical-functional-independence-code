options(stringsAsFactors=FALSE)
root <- normalizePath('.', mustWork=TRUE)
out <- file.path(root,'outputs','results5_heterogeneity_analysis')
figdir <- file.path(out,'figures'); dir.create(figdir,recursive=TRUE,showWarnings=FALSE)

rq1 <- read.csv(file.path(root,'outputs','rq1_phenomenon_analysis','rq1_latest_vs_earliest_summary.csv'))
rq1 <- transform(rq1, outcome='Later-wave difference', yi=difference*100, sei=difference_se*100,
                 framework=ifelse(study=='SHARE','SHARE','Independent cohort'))
rq3 <- read.csv(file.path(root,'outputs','rq3_effect_modification_analysis','rq3_composite_primary.csv'))
rq3 <- transform(rq3, outcome='Capacity penalty change', yi=penalty_change*100, sei=change_se*100,
                 framework=ifelse(study=='SHARE','SHARE','Independent cohort'))

reml_meta <- function(y,se,label='') {
  ok <- is.finite(y)&is.finite(se)&se>0; y<-y[ok]; se<-se[ok]; vi<-se^2; k<-length(y)
  if(k<2) stop('Need at least two estimates')
  nll <- function(tau2) { w<-1/(vi+tau2); mu<-sum(w*y)/sum(w); .5*(sum(log(vi+tau2))+log(sum(w))+sum(w*(y-mu)^2)) }
  upper <- max(100,var(y)*20,max(vi)*20)
  tau2 <- optimize(nll,c(0,upper),tol=1e-12)$minimum
  if(nll(0)<=nll(tau2)+1e-8) tau2<-0
  w<-1/(vi+tau2); mu<-sum(w*y)/sum(w); qh<-sum(w*(y-mu)^2)/(k-1)
  se_hk<-sqrt(qh/sum(w)); crit<-qt(.975,df=k-1)
  ci<-mu+c(-1,1)*crit*se_hk
  pi_crit<-qt(.975,df=max(1,k-2)); pi<-mu+c(-1,1)*pi_crit*sqrt(tau2+se_hk^2)
  wf<-1/vi; muf<-sum(wf*y)/sum(wf); Q<-sum(wf*(y-muf)^2); df<-k-1
  I2<-if(Q>0) max(0,(Q-df)/Q)*100 else 0
  data.frame(label=label,k=k,estimate=mu,se_hk=se_hk,ci_l=ci[1],ci_u=ci[2],tau2=tau2,tau=sqrt(tau2),I2=I2,Q=Q,Q_df=df,Q_p=pchisq(Q,df,lower.tail=FALSE),pi_l=pi[1],pi_u=pi[2],hk_q=qh)
}

summaries <- function(d,outcome) {
  z <- rbind(
    reml_meta(d$yi,d$sei,'All populations'),
    reml_meta(d$yi[d$study=='SHARE'],d$sei[d$study=='SHARE'],'SHARE countries'),
    reml_meta(d$yi[d$study!='SHARE'],d$sei[d$study!='SHARE'],'Non-SHARE cohorts'))
  z$outcome<-outcome; z
}
s1<-summaries(rq1,'RQ1 later-wave difference')
s3<-summaries(rq3,'RQ3 capacity penalty change')

# Two-stage study-framework sensitivity: summarize SHARE first, retain each other cohort as one study estimate.
two_stage <- function(d,outcome) {
  sh<-reml_meta(d$yi[d$study=='SHARE'],d$sei[d$study=='SHARE'],'SHARE')
  ds<-d[d$study!='SHARE',c('study','yi','sei')]
  stage<-rbind(data.frame(study='SHARE',yi=sh$estimate,sei=sh$se_hk),ds)
  ans<-reml_meta(stage$yi,stage$sei,'Two-stage study-level'); ans$outcome<-outcome
  list(summary=ans,inputs=stage)
}
t1<-two_stage(rq1,'RQ1 later-wave difference'); t3<-two_stage(rq3,'RQ3 capacity penalty change')
summary_all<-rbind(s1,s3,t1$summary,t3$summary)
write.csv(summary_all,file.path(out,'heterogeneity_summary.csv'),row.names=FALSE)
write.csv(transform(rq1,lcl=yi-1.96*sei,ucl=yi+1.96*sei),file.path(out,'rq1_population_estimates_pp.csv'),row.names=FALSE)
write.csv(transform(rq3,lcl=yi-1.96*sei,ucl=yi+1.96*sei),file.path(out,'rq3_population_estimates_pp.csv'),row.names=FALSE)
write.csv(transform(t1$inputs,outcome='RQ1 later-wave difference'),file.path(out,'two_stage_rq1_inputs.csv'),row.names=FALSE)
write.csv(transform(t3$inputs,outcome='RQ3 capacity penalty change'),file.path(out,'two_stage_rq3_inputs.csv'),row.names=FALSE)

loo <- function(d,outcome) {
  do.call(rbind,lapply(seq_len(nrow(d)),function(i){z<-reml_meta(d$yi[-i],d$sei[-i],paste0('Omit ',d$country_name[i]));z$omitted<-d$country_name[i];z$outcome<-outcome;z}))
}
loo_all<-rbind(loo(rq1,'RQ1 later-wave difference'),loo(rq3,'RQ3 capacity penalty change'))
write.csv(loo_all,file.path(out,'leave_one_population_out.csv'),row.names=FALSE)

# Descriptive cross-outcome association on common countries; not a causal/meta-regression claim.
m<-merge(rq1[,c('country_name','study','yi','sei')],rq3[,c('country_name','yi','sei')],by='country_name',suffixes=c('_rq1','_rq3'))
cor_one<-function(x,label){ct<-suppressWarnings(cor.test(x$yi_rq1,x$yi_rq3,method='spearman',exact=FALSE));data.frame(scope=label,k=nrow(x),rho=unname(ct$estimate),p=ct$p.value)}
corr<-rbind(cor_one(m,'All common populations'),cor_one(m[m$study=='SHARE',],'SHARE countries'))
write.csv(m,file.path(out,'cross_outcome_matched_estimates.csv'),row.names=FALSE)
write.csv(corr,file.path(out,'cross_outcome_spearman.csv'),row.names=FALSE)

# Forest-style paired panels.
ord_names<-c('China','England','United States','Mexico',sort(unique(rq1$country_name[rq1$study=='SHARE'])))
make_forest <- function(d,sumrow,file,title,xlab,xlim){
  d$country_name<-factor(d$country_name,levels=rev(ord_names[ord_names%in%d$country_name]));
  png(file,width=2250,height=1900,res=300);par(mar=c(5.3,10.8,2.4,1.2),las=1,cex=.76)
  y<-as.numeric(d$country_name);plot(d$yi,y,xlim=xlim,ylim=c(.3,max(y)+2.4),pch=ifelse(d$study=='SHARE',21,22),bg=ifelse(d$study=='SHARE','#C58A33','#315F7D'),col='white',cex=1.15,yaxt='n',xlab=xlab,ylab='',main=title,bty='n');
  segments(d$yi-1.96*d$sei,y,d$yi+1.96*d$sei,y,col='#6C7780',lwd=1.2);abline(v=0,lty=2,col='#777777');axis(2,at=y,labels=as.character(d$country_name),tick=FALSE)
  ypi<-max(y)+1.55;segments(sumrow$pi_l,ypi,sumrow$pi_u,ypi,lwd=4,col='#9C4E3B');points(c(sumrow$pi_l,sumrow$pi_u),rep(ypi,2),pch='|',cex=1.25,col='#9C4E3B');axis(2,at=ypi,labels='95% prediction interval',tick=FALSE,font=2)
  ym<-max(y)+.78;segments(sumrow$ci_l,ym,sumrow$ci_u,ym,lwd=1.4,col='#9AA1A6');points(sumrow$estimate,ym,pch=23,bg='white',col='#747B80',cex=1.05);axis(2,at=ym,labels='Descriptive mean',tick=FALSE,col.axis='#747B80')
  dev.off()
}
make_forest(rq1,s1[s1$label=='All populations',],file.path(figdir,'Figure6A_RQ1_heterogeneity.png'),'A  Cross-population heterogeneity in later-wave differences', 'Latest minus earliest probability difference  percentage points',c(-11,21))
make_forest(rq3,s3[s3$label=='All populations',],file.path(figdir,'Figure6B_RQ3_heterogeneity.png'),'B  Cross-population heterogeneity in capacity-to-function modification','Latest minus earliest change in IC penalty  percentage points',c(-10,11))

# Cross-outcome scatter.
png(file.path(figdir,'FigureS5_cross_outcome_scatter.png'),width=1900,height=1550,res=300);par(mar=c(4.8,5.2,1.0,1.0))
plot(m$yi_rq1,m$yi_rq3,pch=ifelse(m$study=='SHARE',21,22),bg=ifelse(m$study=='SHARE','#C58A33','#315F7D'),col='white',cex=1.25,xlim=c(-8,18),ylim=c(-3.6,2.1),xlab='RQ1 later-wave difference  percentage points',ylab='RQ3 change in 10-point IC penalty  percentage points',bty='n');abline(h=0,v=0,lty=2,col='#888888');sel<-m$study!='SHARE'|m$country_name%in%c('Poland','Portugal','Slovenia','Italy','Estonia','Greece');text(m$yi_rq1[sel],m$yi_rq3[sel],labels=m$country_name[sel],pos=4,cex=.64,offset=.35,xpd=NA);dev.off()

cat('Completed Results 5 heterogeneity analysis\n');print(summary_all);print(corr)
