suppressPackageStartupMessages({library(survival);library(sandwich)})
a<-commandArgs(FALSE);root<-normalizePath(file.path(dirname(sub('--file=','',a[grepl('^--file=',a)])),'../..'));o<-file.path(root,'code/results/reanalysis');set.seed(20261203)
write<-function(x,f)write.table(x,file.path(o,f),sep='\t',quote=FALSE,row.names=FALSE)
s<-read.csv(file.path(root,'code/data/sources/Yuan2.csv'));s$sex<-toupper(s$sex);stopifnot(all(s$censor%in%c(0,1)),all(s$lifespandays>0));s$event<-1-s$censor
r<-lapply(split(s,interaction(s$strain,s$sex,drop=TRUE)),function(d){f<-survfit(Surv(lifespandays,event)~1,data=d);t<-summary(f)$table;data.frame(strain=d$strain[1],sex=d$sex[1],n=nrow(d),events=sum(d$event),median=t['median'],low=t['0.95LCL'],high=t['0.95UCL'])});km<-do.call(rbind,r);write(km,'lifespan_KM.tsv')
legacy<-read.delim(file.path(root,'code/data/strain_median_lifespans.tsv'));names(legacy)[1:2]<-c('strain','sex');comparison<-merge(km,legacy,by=c('strain','sex'),all=TRUE);comparison$difference<-comparison$median-comparison$median_lifespan_days;write(comparison,'lifespan_source_comparison.tsv')
m<-read.delim(file.path(o,'mice.tsv'));m$missing_fraction<-ifelse(m$n_rows>0,m$n_unscored/m$n_rows,0)
allpred<-list();assoc<-list()
for(cohort in c('12M','20M')){
 d<-m[m$cohort==cohort,];agg<-aggregate(d[,c('n_pairs','contrib_lower','missing_fraction')],d[,c('strain','sex')],mean);nn<-aggregate(d$mouse,d[,c('strain','sex')],length);names(nn)[3]<-'n_pathology';agg<-merge(agg,nn);dd<-merge(agg,km,by=c('strain','sex'));dd<-subset(dd,n_pathology>=3&is.finite(median));dd$sex<-factor(dd$sex)
 # A small fixed feature set avoids tuning on 30 strains; every sex of a strain is held out together.
 for(st in unique(dd$strain)){
 tr<-dd[dd$strain!=st,];te<-dd[dd$strain==st,];base<-lm(median~sex,data=tr);f<-lm(median~sex+n_pairs+contrib_lower+missing_fraction,data=tr)
 te$baseline<-predict(base,te);te$prediction<-predict(f,te);te$cohort<-cohort;allpred[[length(allpred)+1]]<-te
 }
 for(v in c('n_pairs','contrib_lower','missing_fraction')){f<-lm(reformulate(c('sex',v),response='median'),data=dd);V<-vcovCL(f,cluster=dd$strain,type='HC1');sm<-cbind(coef(f),sqrt(diag(V)),0,2*pt(-abs(coef(f)/sqrt(diag(V))),df=length(unique(dd$strain))-1));assoc[[length(assoc)+1]]<-data.frame(cohort=cohort,predictor=v,n_cells=nrow(dd),n_strains=length(unique(dd$strain)),estimate=sm[v,1],se=sm[v,2],p=sm[v,4])}
}
p<-do.call(rbind,allpred);write(p,'lifespan_predictions.tsv');aa<-do.call(rbind,assoc);aa$q<-p.adjust(aa$p,'BH');write(aa,'lifespan_associations.tsv')
metrics<-lapply(split(p,p$cohort),function(d){d$err<-(d$prediction-d$median)^2;d$baseerr<-(d$baseline-d$median)^2;st<-aggregate(d[,c('err','baseerr')],list(strain=d$strain),mean);boot<-replicate(2000,{q<-st[sample(nrow(st),replace=TRUE),];sqrt(mean(q$err))-sqrt(mean(q$baseerr))});data.frame(cohort=d$cohort[1],n_strains=nrow(st),n_cells=nrow(d),RMSE=sqrt(mean(st$err)),baseline_RMSE=sqrt(mean(st$baseerr)),difference=sqrt(mean(st$err))-sqrt(mean(st$baseerr)),low=quantile(boot,.025),high=quantile(boot,.975))});write(do.call(rbind,metrics),'lifespan_prediction_metrics.tsv')
capture.output(sessionInfo(),file=file.path(o,'R_session_lifespan.txt'))
