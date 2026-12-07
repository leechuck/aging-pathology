a<-commandArgs(FALSE);root<-normalizePath(file.path(dirname(sub('--file=','',a[grepl('^--file=',a)])),'../..'));.libPaths(c(file.path(root,'code/vendor/Rlib'),.libPaths()));suppressPackageStartupMessages({library(rrBLUP);library(vegan)})
o<-file.path(root,'code/results/reanalysis');g<-file.path(o,'genetics');set.seed(20261203)
write<-function(x,f)write.table(x,file.path(o,f),sep='\t',quote=FALSE,row.names=FALSE)
ids<-read.delim(file.path(g,'kinship.rel.id'),check.names=FALSE)[[1]];map<-read.delim(file.path(g,'samples.tsv'));strains<-map$strain[match(ids,map$id)];K<-as.matrix(read.table(file.path(g,'kinship.rel')));dimnames(K)<-list(strains,strains);K<-(K+t(K))/2
# PLINK's text rounding can introduce tiny negative eigenvalues; project only those to zero.
e<-eigen(K,symmetric=TRUE);stopifnot(min(e$values)> -1e-4);K<-e$vectors%*%diag(pmax(e$values,0))%*%t(e$vectors);dimnames(K)<-list(strains,strains);K<-K/mean(diag(K));write(data.frame(strain=strains,K,check.names=FALSE),'kinship_matrix.tsv')
m<-read.delim(file.path(o,'mice.tsv'));x<-read.delim(file.path(o,'presence_PAMT_direct.tsv'),check.names=FALSE);rownames(x)<-x$mouse;x$mouse<-NULL
out<-list();fits<-list()
for(panel in c('all_exact','classical')){
 keep<-if(panel=='classical')setdiff(strains,c('CAST/EiJ','PWD/PhJ','WSB/EiJ')) else strains
 for(co in c('12M','20M','LONG'))for(sx in c('F','M')){
 d<-m[m$cohort==co&m$sex==sx&m$strain%in%keep,];ns<-table(d$strain);d<-d[d$strain%in%names(ns[ns>=3]),];if(length(unique(d$strain))<10)next
 pp<-aggregate(x[d$mouse,,drop=FALSE],list(strain=d$strain),mean);ss<-pp$strain;pp$strain<-NULL;P<-dist(pp);kk<-K[ss,ss];G<-as.dist(sqrt(pmax(outer(diag(kk),diag(kk),'+')-2*kk,0)))
 f<-mantel(P,G,method='spearman',permutations=9999);out[[length(out)+1]]<-data.frame(panel=panel,cohort=co,sex=sx,n_strains=length(ss),rho=unname(f$statistic),p_positive=f$signif)
 }
 d<-m[m$cohort%in%c('12M','20M')&m$strain%in%keep,];d$strain<-factor(d$strain);d$sex<-factor(d$sex);d$year<-factor(d$year);Z<-model.matrix(~strain-1,d);colnames(Z)<-levels(d$strain);X<-model.matrix(~age20+sex+year,d);kk<-K[levels(d$strain),levels(d$strain)]
 for(covariance in c('marker_relatedness','independent_strains'))for(y in c('n_pairs','contrib_lower')){
 cc<-if(covariance=='marker_relatedness')kk else diag(ncol(Z));f<-mixed.solve(d[[y]],Z=Z,K=cc,X=X,method='REML',SE=TRUE);i<-match('age20',colnames(X));fits[[length(fits)+1]]<-data.frame(panel=panel,covariance=covariance,outcome=y,n=nrow(d),n_strains=ncol(Z),age_difference=f$beta[i],se=sqrt(f$beta.SE[i]^2),low=f$beta[i]-1.96*f$beta.SE[i],high=f$beta[i]+1.96*f$beta.SE[i],strain_variance=f$Vu,residual_variance=f$Ve)
 }
}
r<-do.call(rbind,out);r$q<-p.adjust(r$p_positive,'holm');write(r,'genetic_profile_associations.tsv');write(do.call(rbind,fits),'kinship_models.tsv');capture.output(sessionInfo(),file=file.path(o,'R_session_genetics.txt'))
