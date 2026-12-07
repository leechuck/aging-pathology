suppressPackageStartupMessages({library(brglm2);library(ordinal);library(mgcv)})
a<-commandArgs(FALSE);root<-normalizePath(file.path(dirname(sub('--file=','',a[grepl('^--file=',a)])),'../..'));o<-file.path(root,'code/results/reanalysis')
read<-function(f)read.delim(file.path(o,f),check.names=FALSE,stringsAsFactors=FALSE)
m<-read('mice.tsv');rownames(m)<-m$mouse;m<-subset(m,cohort %in% c('12M','20M'));m$strain<-factor(m$strain);m$sex<-factor(m$sex);m$year<-factor(m$year);m$cell<-interaction(m$strain,m$sex,drop=TRUE);m$has_diagnosis<-tolower(m$has_diagnosis)=='true'
z<-read('presence_PAMT.tsv');rownames(z)<-z$mouse;s<-read('severity.tsv');rownames(s)<-s$mouse;fam<-read('test_family.tsv');res<-list();ord<-list();cmh<-list();warn<-list()
write<-function(x,f){x[]<-lapply(x,function(v)if(is.character(v))gsub('[\r\n\t]+',' ',v) else v);write.table(x,file.path(o,f),sep='\t',row.names=FALSE,quote=FALSE,na='NA')}
fitbr<-function(d,form){ww<-character();f<-withCallingHandlers(glm(form,data=d,family=binomial(),method=brglmFit,type='AS_mean',control=brglmControl(maxit=200)),warning=function(w){ww<<-c(ww,conditionMessage(w));invokeRestart('muffleWarning')});attr(f,'warnings')<-paste(unique(ww),collapse=' | ');f}
standardize<-function(f,d){d0<-d;d1<-d;d0$age20<-0;d1$age20<-1;X0<-model.matrix(delete.response(terms(f)),d0,contrasts.arg=f$contrasts);X1<-model.matrix(delete.response(terms(f)),d1,contrasts.arg=f$contrasts);b<-coef(f);V<-vcov(f);ok<-is.finite(b);X0<-X0[,names(b)[ok],drop=FALSE];X1<-X1[,names(b)[ok],drop=FALSE];b<-b[ok];V<-V[ok,ok,drop=FALSE];p0<-plogis(X0%*%b);p1<-plogis(X1%*%b);g<-colMeans(X1*as.vector(p1*(1-p1))-X0*as.vector(p0*(1-p0)));delta<-mean(p1-p0);se<-sqrt(drop(t(g)%*%V%*%g));c(prev12=mean(p0),prev20=mean(p1),risk_difference=delta,rd_se=se,rd_low=max(-1,delta-1.96*se),rd_high=min(1,delta+1.96*se))}
cmhfun<-function(d,group,minn=3){tabs<-lapply(split(d,d[[group]]),function(q){if(sum(q$age20==0)<minn||sum(q$age20==1)<minn)return(NULL);table(factor(q$y,levels=c(1,0)),factor(q$age20,levels=c(1,0)))});tabs<-Filter(Negate(is.null),tabs);if(length(tabs)<2)return(c(p=1,OR=NA,n_strata=length(tabs),informative=0));arr<-array(unlist(tabs),c(2,2,length(tabs)));f<-tryCatch(suppressWarnings(mantelhaen.test(arr,correct=FALSE)),error=function(e)NULL);if(is.null(f)||!is.finite(f$p.value))return(c(p=1,OR=NA,n_strata=length(tabs),informative=0));c(p=f$p.value,OR=unname(f$estimate),n_strata=length(tabs),informative=1)}
fam$is_composite<-tolower(fam$is_composite)=='true'
for(t in if('--heterogeneity-only'%in%commandArgs(TRUE)) character() else fam$term){
 d<-m;d$y<-z[rownames(d),t];d$cell_year<-interaction(d$cell,d$year,drop=TRUE)
 for(gr in c('cell','cell_year')){r<-cmhfun(d,gr);cmh[[length(cmh)+1]]<-data.frame(term=t,outcome='presence',stratification=gr,t(r),check.names=FALSE)}
 for(model in c('cohort_strain_sex','plus_year','sex_interaction','year7_only','exclude_empty')){
  dd<-d;form<-y~age20+sex+strain
  if(model %in% c('plus_year','exclude_empty'))form<-y~age20+sex+strain+year
  if(model=='sex_interaction')form<-y~age20*sex+strain+year
  if(model=='exclude_empty')dd<-subset(dd,has_diagnosis)
  if(model=='year7_only')dd<-subset(dd,year=='7')
  # Only strain-sex cells with >=3 animals at both ages for direct contrasts.
  tab<-table(dd$cell,dd$age20);cells<-rownames(tab)[apply(tab>=3,1,all)];dd<-droplevels(dd[dd$cell %in% cells,])
  if(nrow(dd)<40||length(unique(dd$y))<2){warn[[length(warn)+1]]<-data.frame(term=t,model=model,status='insufficient variation/support');next}
  f<-tryCatch(fitbr(dd,form),error=function(e)e)
  if(inherits(f,'error')){warn[[length(warn)+1]]<-data.frame(term=t,model=model,status=conditionMessage(f));next}
  sm<-coef(summary(f));target<-if(model=='sex_interaction')'age20:sexM' else 'age20';if(!target %in% rownames(sm))next
  st<-standardize(f,dd);r<-data.frame(term=t,model=model,n=nrow(dd),events=sum(dd$y),estimate=sm[target,1],se=sm[target,2],p=sm[target,4],OR=exp(sm[target,1]),OR_low=exp(sm[target,1]-1.96*sm[target,2]),OR_high=exp(sm[target,1]+1.96*sm[target,2]),converged=f$converged,warnings=attr(f,'warnings'),t(st),check.names=FALSE);res[[length(res)+1]]<-r
 }
 # Reproduce dichotomised grade with both thresholds; preserve full prespecified family p=1 for degeneracy.
 dd<-d;dd$score<-s[rownames(dd),t];dd<-dd[dd$y==1&is.finite(dd$score),]
 for(th in c(2,3)){dd$y<-as.integer(dd$score>=th);for(gr in c('cell','cell_year')){r<-cmhfun(dd,gr);cmh[[length(cmh)+1]]<-data.frame(term=t,outcome=paste0('grade_ge',th),stratification=gr,t(r),check.names=FALSE)}}
 # Ordinal random-intercept model only with adequate ordered-category support.
 dd<-droplevels(dd);freq<-table(dd$score);eligible<-nrow(dd)>=60 && sum(freq>=5)>=3 && length(unique(dd$age20))==2 && length(unique(dd$year))==2 && length(unique(dd$sex))==2
 if(eligible){dd$grade<-ordered(dd$score);ww<-character();f<-tryCatch(withCallingHandlers(clmm(grade~age20+sex+year+(1|strain),data=dd,Hess=TRUE,nAGQ=1,control=clmm.control(maxIter=200)),warning=function(w){ww<<-c(ww,conditionMessage(w));invokeRestart('muffleWarning')}),error=function(e)e)
  if(!inherits(f,'error')){sm<-coef(summary(f));if('age20'%in%rownames(sm)){ord[[length(ord)+1]]<-data.frame(term=t,n=nrow(dd),estimate=sm['age20',1],se=sm['age20',2],p=sm['age20',4],OR=exp(sm['age20',1]),OR_low=exp(sm['age20',1]-1.96*sm['age20',2]),OR_high=exp(sm['age20',1]+1.96*sm['age20',2]),max_gradient=max(abs(f$gradient)),warnings=paste(unique(ww),collapse=' | '))}}
  else warn[[length(warn)+1]]<-data.frame(term=t,model='ordinal_random_strain',status=conditionMessage(f))
 }
 cat(t,'completed\n');flush.console()
 # Checkpoint after each class.
 rr<-do.call(rbind,res);rr$q<-ave(ifelse(rr$converged&is.finite(rr$p),rr$p,1),rr$model,FUN=function(p)p.adjust(p,'BH'));write(rr,'age_models.tsv')
 cc<-do.call(rbind,cmh);cc$q<-ave(cc$p,interaction(cc$outcome,cc$stratification),FUN=function(p)p.adjust(p,'BH'));write(cc,'cmh.tsv')
 if(length(ord)){oo<-do.call(rbind,ord);oo$valid<-is.finite(oo$p)&is.finite(oo$se)&oo$max_gradient<1e-3;oo$q<-p.adjust(ifelse(oo$valid,oo$p,1),'BH');write(oo,'ordinal_models.tsv')}
 if(length(warn))write(do.call(rbind,warn),'model_warnings.tsv')
}
# Partially pooled strain-specific age slopes, largest 20 direct composite classes by prevalence.
candidates<-fam[fam$is_composite & fam$prevalence>=.1 & fam$prevalence<=.8,];candidates<-head(candidates[order(-candidates$prevalence,candidates$term),],20)
het<-list();slopes<-list();ascope<-read('anatomical_scope.tsv')
for(t in candidates$term){d<-m;d$y<-z[rownames(d),t];sx<-ascope$sex_scope[match(t,ascope$term)];if(sx!='both')d<-droplevels(d[d$sex==sx,]);form<-if(nlevels(d$sex)==1)y~age20+year+s(strain,bs='re')+s(strain,by=age20,bs='re') else y~age20*sex+year+s(strain,bs='re')+s(strain,by=age20,bs='re');f<-tryCatch(gam(form,family=binomial(),data=d,method='REML'),error=function(e)e)
 if(inherits(f,'error'))next
 sm<-summary(f);h<-as.data.frame(sm$s.table);h$smooth<-rownames(h);h$term<-t;h$outer_convergence<-if(is.null(f$outer.info$conv))'unavailable' else f$outer.info$conv;h$max_outer_gradient<-if(is.null(f$outer.info$grad))NA_real_ else max(abs(f$outer.info$grad));h$valid<-f$converged & h$outer_convergence=='full convergence';het[[length(het)+1]]<-h
 for(sex in levels(d$sex)){nd<-expand.grid(strain=levels(d$strain),sex=sex,year='7',age20=0);nd$strain<-factor(nd$strain,levels=levels(d$strain));nd$sex<-factor(nd$sex,levels=levels(d$sex));nd$year<-factor(nd$year,levels=levels(d$year));X0<-predict(f,nd,type='lpmatrix');nd$age20<-1;X1<-predict(f,nd,type='lpmatrix');X<-X1-X0;b<-drop(X%*%coef(f));se<-sqrt(rowSums((X%*%vcov(f,unconditional=TRUE))*X));slopes[[length(slopes)+1]]<-data.frame(term=t,strain=nd$strain,sex=sex,logOR=b,se=se,low=b-1.96*se,high=b+1.96*se,converged=f$converged,valid=h$valid[1])}
 cat('heterogeneity',t,'completed\n');flush.console()
}
if(length(het)){h<-do.call(rbind,het);h$q<-p.adjust(ifelse(h$valid,h[['p-value']],1),'BH');write(h,'age_heterogeneity.tsv');write(do.call(rbind,slopes),'strain_age_slopes.tsv')}
capture.output(sessionInfo(),file=file.path(o,'R_session_age.txt'))
