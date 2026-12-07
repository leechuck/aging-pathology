suppressPackageStartupMessages({library(vegan);library(permute)})
a<-commandArgs(FALSE);root<-normalizePath(file.path(dirname(sub('--file=','',a[grepl('^--file=',a)])),'../..'));o<-file.path(root,'code/results/reanalysis');set.seed(20261203)
read<-function(f)read.delim(file.path(o,f),check.names=FALSE,stringsAsFactors=FALSE)
write<-function(x,f)write.table(x,file.path(o,f),sep='\t',row.names=FALSE,quote=FALSE)
m<-read('mice.tsv');rownames(m)<-m$mouse;m<-m[m$cohort!='6M'&tolower(m$has_diagnosis)=='true',];for(v in c('strain','sex','cohort','year'))m[[v]]<-factor(m[[v]])
res<-list();disps<-list();centroids<-list();overall<-list()
for(rep in c('PAMT_direct','PAMT','MPATH')){
 x<-read(paste0('presence_',rep,'.tsv'));rownames(x)<-x$mouse;x$mouse<-NULL;x<-x[rownames(m),,drop=FALSE];x<-x[,colSums(x)>0,drop=FALSE]
 d<-vegdist(x,method='jaccard',binary=TRUE);stopifnot(all(is.finite(d)))
 for(cell in unique(interaction(m$sex,m$cohort,drop=TRUE))){
  ii<-which(interaction(m$sex,m$cohort,drop=TRUE)==cell);dd<-droplevels(m[ii,]);keep<-names(which(table(dd$strain)>=3));ii<-ii[m$strain[ii]%in%keep];dd<-droplevels(m[ii,]);ds<-as.dist(as.matrix(d)[ii,ii]);n<-nrow(dd);k<-nlevels(dd$strain)
  for(metric in c('original','sqrt')){
   dx<-if(metric=='sqrt')sqrt(ds) else ds
   f<-adonis2(dx~strain,data=dd,permutations=999,by='margin');g<-betadisper(dx,dd$strain,type='median',bias.adjust=TRUE);gp<-permutest(g,permutations=999)
   res[[length(res)+1]]<-data.frame(representation=rep,cell=as.character(cell),metric=metric,n=n,k=k,R2=f$R2[1],adjusted_R2=1-(1-f$R2[1])*(n-1)/(n-k),F=f$F[1],p=f$`Pr(>F)`[1])
   disps[[length(disps)+1]]<-data.frame(representation=rep,cell=as.character(cell),metric=metric,F=gp$tab$F[1],p=gp$tab$`Pr(>F)`[1],negative_eigenvalues=sum(g$eig< -1e-9))
   z<-aggregate(g$distances,list(strain=dd$strain),mean);z$representation<-rep;z$cell<-as.character(cell);z$metric<-metric;centroids[[length(centroids)+1]]<-z
  }
  cat(rep,as.character(cell),'done\n');flush.console()
 }
 # Fixed-age marginal effects, each tested with design-specific exchangeability blocks.
 ii<-which(m$cohort%in%c('12M','20M'));dd<-droplevels(m[ii,]);dx<-as.dist(as.matrix(d)[ii,ii])
 for(target in c('age20','sex','strain')){
  blockvars<-switch(target,age20=c('strain','sex','year'),sex=c('strain','cohort','year'),strain=c('sex','cohort','year'))
  blocks<-interaction(dd[,blockvars],drop=TRUE);perm<-how(nperm=999,blocks=blocks)
  f<-adonis2(dx~age20+sex+year+strain,data=dd,permutations=perm,by='margin')
  overall[[length(overall)+1]]<-data.frame(representation=rep,target=target,blocks=paste(blockvars,collapse='+'),R2=f[target,'R2'],F=f[target,'F'],p=f[target,'Pr(>F)'],df=f[target,'Df'])
 }
 rr<-do.call(rbind,res);rr$q<-ave(rr$p,interaction(rr$representation,rr$metric),FUN=function(x)p.adjust(x,'holm'));write(rr,'profiles.tsv');ddp<-do.call(rbind,disps);ddp$q<-ave(ddp$p,interaction(ddp$representation,ddp$metric),FUN=function(x)p.adjust(x,'holm'));write(ddp,'dispersion.tsv');write(do.call(rbind,centroids),'dispersion_by_strain.tsv');ov<-do.call(rbind,overall);ov$q<-p.adjust(ov$p,'holm');write(ov,'profiles_adjusted.tsv')
}
capture.output(sessionInfo(),file=file.path(o,'R_session_profiles.txt'))
