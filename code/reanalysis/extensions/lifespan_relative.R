source('code/reanalysis/extensions/common.R')
s<-read.csv(file.path(root,'code/data/sources/Yuan2.csv'));s$sex<-toupper(s$sex);s$event<-1-s$censor;stopifnot(all(s$event%in%0:1));s$key<-paste(s$strain,s$sex,sep='|');m$key<-paste(m$strain,m$sex,sep='|')
km<-do.call(rbind,lapply(split(s,s$key),function(v){f<-survfit(Surv(lifespandays,event)~1,v);t<-summary(f)$table;data.frame(strain=v$strain[1],sex=v$sex[1],n=nrow(v),events=sum(v$event),median=t['median'],low=t['0.95LCL'],high=t['0.95UCL'])}));write(km,'lifespan_KM.tsv');K<-as.matrix(read.delim(file.path(root,'code/results/reanalysis/kinship_matrix.tsv'),row.names=1,check.names=FALSE));.libPaths(c(file.path(root,'code/vendor/Rlib'),.libPaths()));library(rrBLUP)
assoc<-list();pred<-list();influence<-list();kin<-list()
for(cohort in c('12M','20M')){
 d<-m[m$cohort==cohort,];agg<-aggregate(d[,c('neoplastic_count','nonneoplastic_count','n_pairs','contrib_lower')],d[,c('strain','sex')],mean);nn<-aggregate(d$mouse,d[,c('strain','sex')],length);names(nn)[3]<-'n_pathology';dd<-merge(merge(agg,nn),km,by=c('strain','sex'));dd<-subset(dd,n_pathology>=3&is.finite(median));dd$sex<-factor(dd$sex)
 for(v in c('neoplastic_count','nonneoplastic_count')){
  f<-lm(reformulate(c('sex',v),'median'),dd);z<-robust(f,v,dd$strain);names(z)<-c('estimate','se','low','high','p');assoc[[length(assoc)+1]]<-data.frame(cohort,predictor=v,n_cells=nrow(dd),n_strains=length(unique(dd$strain)),t(z),check.names=FALSE)
  for(st in unique(dd$strain)){ds<-dd[dd$strain!=st,];ff<-lm(reformulate(c('sex',v),'median'),ds);influence[[length(influence)+1]]<-data.frame(cohort,predictor=v,omitted_strain=st,estimate=coef(ff)[v])}
  ds<-dd[dd$strain%in%rownames(K),];Z<-model.matrix(~0+factor(strain,levels=rownames(K)),ds);X<-model.matrix(reformulate(c('sex',v)),ds);ff<-mixed.solve(ds$median,Z=Z,K=K,X=X,SE=TRUE);j<-which(colnames(X)==v);kin[[length(kin)+1]]<-data.frame(cohort,predictor=v,n_cells=nrow(ds),n_strains=length(unique(ds$strain)),estimate=ff$beta[j],se=ff$beta.SE[j],Vu=ff$Vu,Ve=ff$Ve)
 }
 for(st in unique(dd$strain)){
  tr<-dd[dd$strain!=st,];te<-dd[dd$strain==st,];te$cohort<-cohort
  for(n in c('baseline','overall_count','components')){f<-lm(switch(n,baseline=median~sex,overall_count=median~sex+n_pairs,components=median~sex+neoplastic_count+nonneoplastic_count),tr);te[[n]]<-predict(f,te)}
  pred[[length(pred)+1]]<-te
 }
}
a<-do.call(rbind,assoc);a$q<-p.adjust(a$p,'BH');write(a,'component_lifespan_associations.tsv');write(do.call(rbind,influence),'component_lifespan_influence.tsv');write(do.call(rbind,kin),'component_lifespan_kinship.tsv');pr<-do.call(rbind,pred);write(pr,'component_lifespan_predictions.tsv')
metrics<-list()
for(co in unique(pr$cohort)){d<-pr[pr$cohort==co,];for(comp in c('baseline','overall_count')){d$err<-(d$components-d$median)^2;d$ref<-(d[[comp]]-d$median)^2;st<-aggregate(d[,c('err','ref')],list(strain=d$strain),mean);b<-replicate(2000,{q<-st[sample(nrow(st),replace=TRUE),];sqrt(mean(q$err))-sqrt(mean(q$ref))});metrics[[length(metrics)+1]]<-data.frame(cohort=co,reference=comp,n_strains=nrow(st),RMSE=sqrt(mean(st$err)),reference_RMSE=sqrt(mean(st$ref)),difference=sqrt(mean(st$err))-sqrt(mean(st$ref)),low=quantile(b,.025),high=quantile(b,.975))}}
write(do.call(rbind,metrics),'component_lifespan_metrics.tsv')
# Separate survival animals define mortality percentile at the pathology age.
curves<-split(s,s$key)
relative<-function(d,curves){rel<-risk<-rep(NA_real_,nrow(d));for(k in intersect(unique(d$key),names(curves))){ss<-curves[[k]];ii<-which(d$key==k);tt<-d$age_days[ii];ff<-survfit(Surv(lifespandays,event)~1,ss);idx<-findInterval(tt,ff$time);sv<-c(1,ff$surv)[idx+1];nr<-vapply(tt,function(t)sum(ss$lifespandays>=t),numeric(1));ok<-tt<=max(ss$lifespandays)&nr>=5;rel[ii[ok]]<-1-sv[ok];risk[ii]<-nr};data.frame(relative_age=rel,n_at_risk=risk)}
z<-relative(m,curves);m$relative_age<-z$relative_age;m$n_at_risk<-z$n_at_risk;write(m[,c('mouse','strain','sex','cohort','age_days','relative_age','n_at_risk')],'relative_age_support.tsv');d<-droplevels(m[is.finite(m$relative_age),]);out<-list();boot<-list();cv<-list()
for(v in c('neoplastic_count','nonneoplastic_count')){
 d$y<-d[[v]]
 for(ex in c('age100','relative_age')){f<-lm(form(d,exposure=ex),d);b<-robust(f,ex);names(b)<-c('estimate','se','low','high','p');out[[length(out)+1]]<-data.frame(outcome=v,predictor=ex,n=nrow(d),n_strains=length(unique(d$strain)),t(b),check.names=FALSE)}
 for(st in unique(d$strain)){
  tr<-droplevels(d[d$strain!=st,]);te<-d[d$strain==st,];for(ex in c('age100','relative_age')){ff<-lm(form(tr,exposure=ex,adjust=c('sex','year')),tr);cv[[length(cv)+1]]<-data.frame(mouse=te$mouse,strain=st,outcome=v,predictor=ex,observed=te$y,predicted=predict(ff,te))}
 }
}
# Bootstrap both survival animals within strain-sex and pathology mice within strain-sex-age cells.
B<-400L
for(b in seq_len(B)){
 cs<-lapply(curves,function(v)v[sample(nrow(v),replace=TRUE),]);dd<-d;rr<-relative(dd,cs);dd$relative_age<-rr$relative_age
 ii<-unlist(lapply(split(seq_len(nrow(dd)),interaction(dd$strain,dd$sex,dd$cohort,drop=TRUE)),function(x)x[sample.int(length(x),length(x),replace=TRUE)]));dd<-droplevels(dd[ii,]);dd<-dd[is.finite(dd$relative_age),]
 for(v in c('neoplastic_count','nonneoplastic_count')){dd$y<-dd[[v]];f<-tryCatch(lm(form(dd,exposure='relative_age'),dd),error=function(e)NULL);boot[[length(boot)+1]]<-data.frame(replicate=b,outcome=v,estimate=if(is.null(f))NA else coef(f)['relative_age'],n=nrow(dd))}
 if(b%%100==0){cat('Relative age bootstrap',b,'/',B,'\n');flush.console()}
}
r<-do.call(rbind,out);r$q<-NA;r$q[r$predictor=='relative_age']<-p.adjust(r$p[r$predictor=='relative_age'],'BH');write(r,'relative_age_models.tsv');bb<-do.call(rbind,boot);write(bb,'relative_age_bootstrap.tsv');write(do.call(rbind,lapply(split(bb,bb$outcome),function(v)data.frame(outcome=v$outcome[1],replicates=nrow(v),successful=sum(is.finite(v$estimate)),low=quantile(v$estimate,.025,na.rm=TRUE),high=quantile(v$estimate,.975,na.rm=TRUE)))),'relative_age_bootstrap_intervals.tsv');write(do.call(rbind,cv),'relative_age_predictions.tsv');capture.output(sessionInfo(),file=file.path(o,'R_session_lifespan_relative.txt'))

cvd<-do.call(rbind,cv);met<-list();set.seed(20261206)
for(v in unique(cvd$outcome)){
 dd<-subset(cvd,outcome==v);dd$err<-(dd$observed-dd$predicted)^2;aa<-aggregate(err~strain+predictor,dd,mean);ww<-reshape(aa,idvar='strain',timevar='predictor',direction='wide');bs<-replicate(2000,{z<-ww[sample(nrow(ww),replace=TRUE),];sqrt(mean(z$err.relative_age))-sqrt(mean(z$err.age100))});met[[v]]<-data.frame(outcome=v,n_strains=nrow(ww),chronological_RMSE=sqrt(mean(ww$err.age100)),relative_RMSE=sqrt(mean(ww$err.relative_age)),difference=sqrt(mean(ww$err.relative_age))-sqrt(mean(ww$err.age100)),low=quantile(bs,.025),high=quantile(bs,.975))
}
write(do.call(rbind,met),'relative_age_prediction_metrics.tsv')
sy<-list();dd<-droplevels(d[d$year=='7',]);for(v in c('neoplastic_count','nonneoplastic_count'))for(ex in c('age100','relative_age')){dd$y<-dd[[v]];f<-lm(form(dd,exposure=ex),dd);z<-robust(f,ex);names(z)<-c('estimate','se','low','high','p');sy[[length(sy)+1]]<-data.frame(outcome=v,predictor=ex,n=nrow(dd),t(z),check.names=FALSE)};write(do.call(rbind,sy),'relative_age_common_year.tsv')
