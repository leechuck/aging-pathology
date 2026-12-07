suppressPackageStartupMessages(library(vegan));a<-commandArgs(FALSE);root<-normalizePath(file.path(dirname(sub('--file=','',a[grepl('^--file=',a)])),'../..'));o<-file.path(root,'code/results/reanalysis');set.seed(20261203)
read<-function(f)read.delim(file.path(o,f),check.names=FALSE);m<-read('mice.tsv');m<-m[m$cohort!='6M'&tolower(m$has_diagnosis)=='true',];rownames(m)<-m$mouse;m$strain<-factor(m$strain);scope<-read('anatomical_scope_all.tsv');conflicts<-unique(read('anatomy_sex_conflicts.tsv')$mouse);out<-list();agreement<-list()
for(cell in unique(paste(m$sex,m$cohort,sep='.'))){d<-m[paste(m$sex,m$cohort,sep='.')==cell,];ns<-table(d$strain);d<-droplevels(d[d$strain%in%names(ns[ns>=3]),]);base<-NULL
 for(rep in c('PAMT_direct','PAMT','PAMT_historical','MPATH')){
 x<-read(paste0('presence_',rep,'.tsv'));rownames(x)<-x$mouse;x$mouse<-NULL;x<-x[rownames(d),,drop=FALSE]
 for(sensitivity in c('all','exclude_conflicted_mice','exclude_sex_specific_features')){
 dd<-d;xx<-x
 if(sensitivity=='exclude_conflicted_mice'){dd<-droplevels(dd[!dd$mouse%in%conflicts,]);xx<-xx[rownames(dd),,drop=FALSE]}
 if(sensitivity=='exclude_sex_specific_features')xx<-xx[,!names(xx)%in%scope$term[scope$sex_scope!='both'],drop=FALSE]
 # Exclude newly empty profiles explicitly after removing features.
 keep<-rowSums(xx)>0;xx<-xx[keep,,drop=FALSE];dd<-droplevels(dd[keep,]);ds<-vegdist(xx,'jaccard',binary=TRUE)
 for(metric in c('original','sqrt')){dx<-if(metric=='sqrt')sqrt(ds) else ds;f<-adonis2(dx~strain,data=dd,permutations=0);n<-nrow(dd);k<-nlevels(dd$strain);out[[length(out)+1]]<-data.frame(cell=cell,representation=rep,sensitivity=sensitivity,metric=metric,n=n,k=k,R2=f$R2[1],adjusted_R2=1-(1-f$R2[1])*(n-1)/(n-k))}
 if(sensitivity=='all'){if(rep=='PAMT_direct')base<-as.numeric(ds) else if(length(base)==length(ds))agreement[[length(agreement)+1]]<-data.frame(cell=cell,representation=rep,n_distances=length(ds),rho=cor(base,as.numeric(ds),method='spearman'))}
 }
 }
 cat(cell,'complete\n')
}
write.table(do.call(rbind,out),file.path(o,'profile_sensitivity.tsv'),sep='\t',quote=FALSE,row.names=FALSE);write.table(do.call(rbind,agreement),file.path(o,'profile_distance_agreement.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
