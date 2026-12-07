suppressPackageStartupMessages({library(brglm2);library(sandwich);library(MASS);library(survival);library(mgcv)})
a<-commandArgs(FALSE);root<-normalizePath(file.path(dirname(sub('--file=','',a[grepl('^--file=',a)])),'../../..'));o<-file.path(root,'code/results/extensions');set.seed(20261205)
write<-function(x,f)write.table(x,file.path(o,f),sep='\t',quote=FALSE,row.names=FALSE,na='NA')
m<-read.delim(file.path(o,'endpoints.tsv'),check.names=FALSE);m<-subset(m,cohort%in%c('12M','20M'));for(v in c('sex','strain','year'))m[[v]]<-factor(m[[v]]);m$age100<-m$age_days/100;m$sex_anatomy_conflict<-tolower(m$sex_anatomy_conflict)=='true'
source(file.path(root,'code/reanalysis/age_helpers.R'))
form<-function(d,response='y',exposure='age20',adjust=c('sex','strain','year'))reformulate(c(exposure,adjust[sapply(adjust,function(v)length(unique(d[[v]]))>1)]),response=response)
robust<-function(f,term,cluster=NULL){V<-if(is.null(cluster))vcovHC(f,type='HC3') else vcovCL(f,cluster=cluster,type='HC1');b<-coef(f)[term];se<-sqrt(V[term,term]);df<-if(is.null(cluster))df.residual(f) else length(unique(cluster))-1;crit<-qt(.975,df);c(estimate=b,se=se,low=b-crit*se,high=b+crit*se,p=2*pt(-abs(b/se),df))}
safe_br<-function(d,formula){f<-fitbr(d,formula);if(!f$converged)f<-glm(formula,data=d,family=binomial(),method=brglmFit,type='AS_mean',control=brglmControl(maxit=1000,slowit=.5));if(!f$converged||any(!is.finite(coef(f))))stop('nonconvergence or rank deficiency');f}
