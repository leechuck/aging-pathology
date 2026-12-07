source('code/reanalysis/extensions/common.R')
res<-list();nb<-list();inter<-list();het<-list();m$category_difference<-m$neoplastic_count-m$nonneoplastic_count
for(outcome in c('neoplastic_count','nonneoplastic_count','category_difference','neoplastic','nonneoplastic'))for(sensitivity in c('primary','common_year','exclude_empty','exclude_conflicts')){
 d<-m;if(sensitivity=='common_year')d<-subset(d,year=='7');if(sensitivity=='exclude_empty')d<-subset(d,n_pairs>0);if(sensitivity=='exclude_conflicts')d<-subset(d,!sex_anatomy_conflict);d<-droplevels(d);d$y<-d[[outcome]]
 binary<-!grepl('count|difference',outcome)
 f<-if(binary)safe_br(d,form(d)) else lm(form(d),d)
 if(binary){s<-coef(summary(f))['age20',];est<-c(estimate=s[1],se=s[2],low=s[1]-1.96*s[2],high=s[1]+1.96*s[2],p=s[4]);extra<-standardize(f,d)}else{est<-robust(f,'age20');extra<-rep(NA_real_,6);names(extra)<-c('prev12','prev20','risk_difference','rd_se','rd_low','rd_high')}
 names(est)<-c('estimate','se','low','high','p');res[[length(res)+1]]<-data.frame(outcome,sensitivity,n=nrow(d),scale=if(binary)'log_odds_ratio' else 'mean_count_difference',t(est),t(extra),check.names=FALSE)
 if(sensitivity=='primary'){
  ff<-if(binary)safe_br(d,form(d,exposure='age20*sex',adjust=c('strain','year'))) else lm(form(d,exposure='age20*sex',adjust=c('strain','year')),d)
  term<-'age20:sexM';if(binary){s<-coef(summary(ff))[term,];v<-c(s[1],s[2],s[1]-1.96*s[2],s[1]+1.96*s[2],s[4])}else v<-robust(ff,term);names(v)<-c('estimate','se','low','high','p');inter[[length(inter)+1]]<-data.frame(outcome,t(v),check.names=FALSE)
 }
 if(grepl('_count$',outcome)){
  z<-tryCatch({po<-glm(form(d),family=poisson(),data=d);fnb<-glm.nb(form(d),data=d,control=glm.control(maxit=100));sm<-coef(summary(fnb))['age20',];data.frame(outcome,sensitivity,n=nrow(d),log_rate_ratio=sm[1],se=sm[2],p=sm[4],theta=fnb$theta,poisson_dispersion=sum(residuals(po,type='pearson')^2)/df.residual(po),converged=fnb$converged && is.null(fnb$th.warn) && is.finite(fnb$SE.theta) && fnb$theta<1e8,error=if(is.null(fnb$th.warn))if(fnb$theta>=1e8)'Poisson boundary; NB dispersion unreliable' else '' else fnb$th.warn)},error=function(e)data.frame(outcome,sensitivity,n=nrow(d),log_rate_ratio=NA,se=NA,p=1,theta=NA,poisson_dispersion=NA,converged=FALSE,error=conditionMessage(e)));nb[[length(nb)+1]]<-z
 }
}
r<-do.call(rbind,res);r$q<-NA;r$q[r$sensitivity=='primary']<-p.adjust(r$p[r$sensitivity=='primary'],'BH');write(r,'age_contrasts.tsv');x<-do.call(rbind,inter);x$q<-p.adjust(x$p,'BH');write(x,'age_sex_interactions.tsv');write(do.call(rbind,nb),'count_sensitivity.tsv')
for(v in c('neoplastic_count','nonneoplastic_count')){
 d<-m;d$y<-d[[v]];f<-gam(y~age20+sex+year+s(strain,bs='re')+s(strain,by=age20,bs='re'),data=d,method='REML');saveRDS(f,file.path(o,paste0('heterogeneity_',v,'.rds')))
 base<-d[!duplicated(d$strain),];d0<-base;d0$age20<-0;d1<-base;d1$age20<-1;D<-predict(f,d1,type='lpmatrix')-predict(f,d0,type='lpmatrix');b<-drop(D%*%coef(f));se<-sqrt(rowSums((D%*%vcov(f,unconditional=TRUE))*D));het[[v]]<-data.frame(outcome=v,strain=base$strain,age_difference=b,se=se,low=b-1.96*se,high=b+1.96*se,converged=f$converged)
}
write(do.call(rbind,het),'strain_age_partial_pooling.tsv');cat('Age models complete\n');flush.console()
pairs<-read.delim(file.path(o,'pair_family.tsv'));pr<-list();stab<-list()
for(i in seq_len(nrow(pairs))){
 pair<-pairs[i,];dd<-m;if(pair$sex_scope!='both')dd<-subset(dd,sex==pair$sex_scope);dd$y<-dd[[pair$outcome]];dd$exposure<-dd[[pair$exposure]]
 for(sensitivity in c('primary','common_year','exclude_conflicts')){
 d<-dd;if(sensitivity=='common_year')d<-subset(d,year=='7');if(sensitivity=='exclude_conflicts')d<-subset(d,!sex_anatomy_conflict);d<-droplevels(d);eligible<-min(sum(d$y),sum(1-d$y),sum(d$exposure),sum(1-d$exposure))>=10 && sum(d$y*d$exposure)>=5
 f<-if(eligible)tryCatch(safe_br(d,form(d,exposure=c('exposure','age20'))),error=function(e)e) else simpleError('insufficient margins or joint positives')
 if(inherits(f,'error')){b<-se<-NA;p<-1;status<-conditionMessage(f)}else{s<-coef(summary(f))['exposure',];b<-s[1];se<-s[2];p<-s[4];status<-'ok'}
 pr[[length(pr)+1]]<-data.frame(outcome=pair$outcome,exposure=pair$exposure,sensitivity,n=nrow(d),joint=sum(d$y*d$exposure),outcome_positive=sum(d$y),exposure_positive=sum(d$exposure),logOR=b,se,p,status)
 if(sensitivity=='primary'&&status=='ok')for(st in unique(d$strain)){
  ds<-droplevels(d[d$strain!=st,]);z<-tryCatch({ff<-safe_br(ds,form(ds,exposure=c('exposure','age20')));s<-coef(summary(ff))['exposure',];c(s[1],s[2],s[4])},error=function(e)c(NA,NA,1));stab[[length(stab)+1]]<-data.frame(outcome=pair$outcome,exposure=pair$exposure,omitted_strain=st,logOR=z[1],se=z[2],p=z[3])
 }
 }
 cat('Pair',i,'complete\n');flush.console()
}
x<-do.call(rbind,pr);x$q<-NA;x$q[x$sensitivity=='primary']<-p.adjust(x$p[x$sensitivity=='primary'],'BH');write(x,'lesion_pairs.tsv');write(do.call(rbind,stab),'lesion_pair_influence.tsv');capture.output(sessionInfo(),file=file.path(o,'R_session_age_pairs.txt'))
