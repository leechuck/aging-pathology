suppressPackageStartupMessages(library(brglm2))
a<-commandArgs(FALSE);root<-normalizePath(file.path(dirname(sub('--file=','',a[grepl('^--file=',a)])),'../..'));o<-file.path(root,'code/results/reanalysis');source(file.path(root,'code/reanalysis/age_helpers.R'))
m<-read.delim(file.path(o,'mice.tsv'));m<-m[m$cohort%in%c('12M','20M'),];rownames(m)<-m$mouse;for(v in c('strain','sex','year'))m[[v]]<-factor(m[[v]]);m$cell<-interaction(m$strain,m$sex);m$age100<-m$age_days/100
z<-read.delim(file.path(o,'presence_PAMT.tsv'),check.names=FALSE);rownames(z)<-z$mouse;scope<-read.delim(file.path(o,'anatomical_scope.tsv'));original<-read.delim(file.path(o,'age_models.tsv'),check.names=FALSE);res<-list();continuous<-list()
for(i in seq_len(nrow(scope))){t<-scope$term[i];d<-m;d$y<-z[rownames(d),t];ss<-scope$sex_scope[i];if(ss!='both')d<-d[d$sex==ss,];d<-droplevels(d)
 tab<-table(d$cell,d$age20);cells<-rownames(tab)[apply(tab>=3,1,all)];d<-droplevels(d[d$cell%in%cells,]);form<-if(ss=='both')y~age100+sex+strain+year else y~age100+strain+year
 f<-fitbr(d,form);sm<-coef(summary(f));continuous[[length(continuous)+1]]<-data.frame(term=t,sex_scope=ss,n=nrow(d),logOR_per_100days=sm['age100',1],se=sm['age100',2],p=sm['age100',4],converged=f$converged)
 if(ss=='both')next
 for(model in c('cohort_strain_sex','plus_year','year7_only','exclude_empty')){dd<-d;if(model=='year7_only')dd<-dd[dd$year=='7',];if(model=='exclude_empty')dd<-dd[tolower(dd$has_diagnosis)=='true',];tab<-table(dd$cell,dd$age20);cells<-rownames(tab)[apply(tab>=3,1,all)];dd<-droplevels(dd[dd$cell%in%cells,]);form<-if(model%in%c('plus_year','exclude_empty'))y~age20+strain+year else y~age20+strain
 if(length(unique(dd$y))<2||nrow(dd)<40)next
 f<-fitbr(dd,form);sm<-coef(summary(f));st<-standardize(f,dd);res[[length(res)+1]]<-data.frame(term=t,model=model,n=nrow(dd),events=sum(dd$y),estimate=sm['age20',1],se=sm['age20',2],p=sm['age20',4],OR=exp(sm['age20',1]),OR_low=exp(sm['age20',1]-1.96*sm['age20',2]),OR_high=exp(sm['age20',1]+1.96*sm['age20',2]),converged=f$converged,warnings=gsub('[\r\n\t]+',' ',attr(f,'warnings')),t(st),check.names=FALSE)
 }
}
r<-do.call(rbind,res);original<-original[!original$term%in%scope$term[scope$sex_scope!='both'],];original$q<-NULL;r<-rbind(original,r);r$sex_scope<-scope$sex_scope[match(r$term,scope$term)];r$q<-ave(ifelse(r$converged&r$p<=1,r$p,1),r$model,FUN=function(v)p.adjust(v,'BH'));write.table(r,file.path(o,'age_models_anatomical.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
c<-do.call(rbind,continuous);c$q<-p.adjust(ifelse(c$converged,c$p,1),'BH');write.table(c,file.path(o,'age_continuous.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
