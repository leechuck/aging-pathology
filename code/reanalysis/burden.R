suppressPackageStartupMessages({library(sandwich);library(brglm2)})
a<-commandArgs(FALSE);root<-normalizePath(file.path(dirname(sub('--file=','',a[grepl('^--file=',a)])),'../..'));o<-file.path(root,'code/results/reanalysis');set.seed(20261203)
m<-read.delim(file.path(o,'mice.tsv'),check.names=FALSE);d<-subset(m,cohort%in%c('12M','20M'));for(v in c('strain','sex','year'))d[[v]]<-factor(d[[v]])
write<-function(x,f)write.table(x,file.path(o,f),sep='\t',quote=FALSE,row.names=FALSE)
# HC3 estimates mean differences without assuming normally distributed burdens.
res<-list();bs<-list()
for(outcome in c('n_pairs','n_recorded_sites','contrib_lower','contrib_upper','contrib_observed','distinct_pair_observed'))for(model in c('adjusted','complete_scores','year7')){
 dd<-d;if(model=='complete_scores')dd<-dd[tolower(dd$complete_scores)=='true',];if(model=='year7')dd<-subset(dd,year=='7');dd<-droplevels(dd)
 form<-if(model=='year7')as.formula(paste(outcome,'~age20+sex+strain')) else as.formula(paste(outcome,'~age20+sex+strain+year'))
 f<-lm(form,data=dd);V<-vcovHC(f,type='HC3');b<-coef(f)['age20'];se<-sqrt(V['age20','age20']);res[[length(res)+1]]<-data.frame(outcome=outcome,model=model,n=nobs(f),difference=b,se=se,low=b-1.96*se,high=b+1.96*se,p=2*pnorm(-abs(b/se)))
}
r<-do.call(rbind,res);r$q<-p.adjust(r$p,'BH');write(r,'burden_models.tsv')
# Sharp bounds for the adjusted OLS age coefficient over all allowed missing grades.
# Regression weights can be negative even within an age group: use their signs.
X<-model.matrix(~age20+sex+strain+year,d);w<-drop(solve(crossprod(X),t(X))['age20',])
lo<-sum(w*ifelse(w>=0,d$contrib_lower,d$contrib_upper));hi<-sum(w*ifelse(w>=0,d$contrib_upper,d$contrib_lower))
write(data.frame(bound=c('lower','upper'),estimate=c(lo,hi)),'burden_bounds.tsv')
# Missingness is an observed outcome, evaluated at mouse level to avoid pseudo-replication.
d$any_missing<-as.integer(d$n_unscored>0);f<-glm(any_missing~age20+sex+strain+year,data=d,family=binomial(),method=brglmFit,type='AS_mean');ss<-coef(summary(f));write(data.frame(term=rownames(ss),ss,check.names=FALSE),'missingness_model.tsv')
capture.output(sessionInfo(),file=file.path(o,'R_session_burden.txt'))
