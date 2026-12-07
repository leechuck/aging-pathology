suppressPackageStartupMessages({library(vegan);library(permute)})
a<-commandArgs(FALSE);root<-normalizePath(file.path(dirname(sub('--file=','',a[grepl('^--file=',a)])),'../..'));o<-file.path(root,'code/results/reanalysis');set.seed(20261203)
m<-read.delim(file.path(o,'mice.tsv'));x<-read.delim(file.path(o,'presence_PAMT_direct.tsv'),check.names=FALSE);rownames(x)<-x$mouse;x$mouse<-NULL
old<-as.matrix(read.delim(file.path(root,'code/data/petkov_genetic_distances.tsv'),row.names=1,check.names=FALSE));keep<-setdiff(intersect(rownames(old),unique(m$strain)),'NOD.B10Sn-H2<b>/J');old<-old[keep,keep]
k<-read.delim(file.path(o,'kinship_matrix.tsv'),row.names=1,check.names=FALSE);k<-as.matrix(k);gd<-sqrt(pmax(outer(diag(k),diag(k),'+')-2*k,0));dimnames(gd)<-dimnames(k)
thresholds<-quantile(gd[upper.tri(gd)],c(.05,.1,.2));res<-list();close<-list()
for(co in c('12M','20M','LONG'))for(sx in c('F','M')){
 for(source in c('historical','marker')){
 G<-if(source=='historical')old else gd;d<-m[m$cohort==co&m$sex==sx&m$strain%in%rownames(G),];ns<-table(d$strain);d<-d[d$strain%in%names(ns[ns>=3]),];pp<-aggregate(x[d$mouse,,drop=FALSE],list(strain=d$strain),mean);ss<-pp$strain;pp$strain<-NULL;D<-as.matrix(dist(pp));GG<-G[ss,ss];n<-length(ss)
 if(source=='historical'){f<-mantel(as.dist(D),as.dist(GG),method='spearman',permutations=9999);res[[length(res)+1]]<-data.frame(cohort=co,sex=sx,n_strains=n,rho=f$statistic,p=f$signif)}
 else {perms<-shuffleSet(n,nset=9999);for(j in seq_along(thresholds)){mask<-upper.tri(GG)&GG<=thresholds[j];if(sum(mask)<2)next;obs<-mean(D[mask]);null<-apply(perms,1,function(ix)mean(D[ix,ix][mask]));close[[length(close)+1]]<-data.frame(cohort=co,sex=sx,quantile=c(.05,.1,.2)[j],threshold=thresholds[j],n_strains=n,n_pairs=sum(mask),observed=obs,null_mean=mean(null),ratio=obs/mean(null),p=(1+sum(null<=obs))/(1+length(null)))}}
 }
}
r<-do.call(rbind,res);r$q<-p.adjust(r$p,'holm');write.table(r,file.path(o,'genetic_historical.tsv'),sep='\t',quote=FALSE,row.names=FALSE);c<-do.call(rbind,close);c$q<-p.adjust(c$p,'holm');write.table(c,file.path(o,'genetic_close_pairs.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
