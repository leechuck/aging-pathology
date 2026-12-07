suppressPackageStartupMessages(library(ordinal))
a<-commandArgs(FALSE);root<-normalizePath(file.path(dirname(sub('--file=','',a[grepl('^--file=',a)])),'../..'));o<-file.path(root,'code/results/reanalysis')
m<-read.delim(file.path(o,'mice.tsv'));m<-m[m$cohort%in%c('12M','20M'),];rownames(m)<-m$mouse;for(v in c('strain','sex','year'))m[[v]]<-factor(m[[v]])
s<-read.delim(file.path(o,'severity.tsv'),check.names=FALSE);rownames(s)<-s$mouse;s$mouse<-NULL;terms<-read.delim(file.path(o,'ordinal_models.tsv'))$term;out<-list()
for(t in terms){d<-m;d$grade<-ordered(s[rownames(d),t]);d<-droplevels(d[!is.na(d$grade),]);r<-tryCatch({f<-clm(grade~age20+sex+year+strain,data=d,maxIter=200);q<-nominal_test(f,scope=~age20);data.frame(term=t,p_nonparallel=q['age20','Pr(>Chi)'],gradient=max(abs(f$gradient)),condition_number=f$cond.H,convergence=f$convergence$code)},error=function(e)data.frame(term=t,p_nonparallel=NA,gradient=NA,condition_number=NA,convergence=NA));out[[length(out)+1]]<-r;cat(t,'done\n')}
r<-do.call(rbind,out);r$q<-p.adjust(ifelse(is.finite(r$p_nonparallel),r$p_nonparallel,1),'BH');write.table(r,file.path(o,'ordinal_diagnostics.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
