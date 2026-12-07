suppressPackageStartupMessages(library(brglm2))
a<-commandArgs(FALSE);root<-normalizePath(file.path(dirname(sub('--file=','',a[grepl('^--file=',a)])),'../..'));o<-file.path(root,'code/results/reanalysis')
write<-function(x,f)write.table(x,file.path(o,f),sep='\t',quote=FALSE,row.names=FALSE)
m<-read.delim(file.path(o,'mice.tsv'));m<-m[m$cohort%in%c('12M','20M'),];rownames(m)<-m$mouse;for(v in c('strain','sex','year'))m[[v]]<-factor(m[[v]])
x<-read.delim(file.path(o,'presence_PAMT_direct.tsv'),check.names=FALSE);rownames(x)<-x$mouse;x$mouse<-NULL;x<-x[rownames(m),];prev<-colMeans(x);terms<-names(sort(prev[prev>=.05&prev<=.8],decreasing=TRUE));terms<-head(terms,20)
# Direct observed composites, with identical sets and anatomical/pathology nesting removed upstream.
edges<-read.delim(file.path(root,'code/data/hierarchy_pamt_term2term.txt'),header=FALSE);parents<-split(edges$V3,edges$V4)
anc<-function(t){a<-character();todo<-parents[[t]];while(length(todo)){a<-union(a,todo);todo<-setdiff(unique(unlist(parents[todo])),a)};a};ancestors<-setNames(lapply(terms,anc),terms)
write(data.frame(term=terms,prevalence=prev[terms]),'cooccurrence_family.tsv');out<-list();excluded<-list()
scope<-read.delim(file.path(o,'anatomical_scope.tsv'));sexscope<-setNames(scope$sex_scope,scope$term)
pairdata<-function(a,b){d<-m;d$y<-x[[a]];d$exposure<-x[[b]];ss<-unique(sexscope[c(a,b)]);ss<-ss[!is.na(ss)&ss!='both'];if(length(ss)==1)d<-d[d$sex==ss,];droplevels(d)}
fit<-function(d){form<-if(nlevels(d$sex)==1)y~exposure+age20+year+strain else y~exposure+age20+sex+year+strain;f<-glm(form,data=d,family=binomial(),method=brglmFit,type='AS_mean',control=brglmControl(maxit=200));if(!f$converged)f<-glm(form,data=d,family=binomial(),method=brglmFit,type='AS_mean',control=brglmControl(maxit=1000,slowit=.5));if(!f$converged)f<-glm(form,data=d,family=binomial(),method=brglmFit,type='AS_mean',control=brglmControl(maxit=10000,slowit=.5));sm<-coef(summary(f));c(beta=sm['exposure',1],se=sm['exposure',2],p=sm['exposure',4],converged=f$converged)}
for(pair in combn(terms,2,simplify=FALSE)){
 a<-pair[1];b<-pair[2];ss<-unique(sexscope[c(a,b)]);ss<-ss[!is.na(ss)&ss!='both'];reason<-if(length(ss)>1)'incompatible_anatomical_sexes' else if(a%in%ancestors[[b]]||b%in%ancestors[[a]])'ancestral_relation' else if(all(x[[a]]==x[[b]]))'identical_membership' else ''
 if(nchar(reason)){excluded[[length(excluded)+1]]<-data.frame(a=a,b=b,reason=reason);next}
 d<-pairdata(a,b);r<-tryCatch(fit(d),error=function(e)c(beta=NA,se=NA,p=1,converged=0));out[[length(out)+1]]<-data.frame(a=a,b=b,n=nrow(d),joint=sum(d$y*d$exposure),t(r),check.names=FALSE)
}
r<-do.call(rbind,out);r$q<-p.adjust(ifelse(r$converged==1&r$p<=1,r$p,1),'BH');write(r,'cooccurrence.tsv');if(length(excluded))write(do.call(rbind,excluded),'cooccurrence_exclusions.tsv')
# Leave-one-strain-out influence on every selected association; stability is descriptive.
stability<-list();for(i in which(r$q<.05)){d<-pairdata(r$a[i],r$b[i]);for(st in levels(d$strain)){rr<-tryCatch(fit(droplevels(d[d$strain!=st,])),error=function(e)c(beta=NA,se=NA,p=1,converged=0));stability[[length(stability)+1]]<-data.frame(a=r$a[i],b=r$b[i],omitted_strain=st,t(rr),check.names=FALSE)};cat(i,'stability done\n');flush.console()}
if(length(stability))write(do.call(rbind,stability),'cooccurrence_stability.tsv')
capture.output(sessionInfo(),file=file.path(o,'R_session_cooccurrence.txt'))
