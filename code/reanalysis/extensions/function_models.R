source('code/reanalysis/extensions/common.R')
family<-read.delim(file.path(o,'function_family.tsv'));ag<-read.delim(file.path(o,'function_aggregate_cells.tsv'));ind<-read.delim(file.path(o,'function_individual_records.tsv'));src<-read.delim(file.path(o,'function_source_values.tsv'));K<-as.matrix(read.delim(file.path(root,'code/results/reanalysis/kinship_matrix.tsv'),row.names=1,check.names=FALSE));.libPaths(c(file.path(root,'code/vendor/Rlib'),.libPaths()));library(rrBLUP)
res<-list();ir<-list();infl<-list();kin<-list();boot<-list();individual_sens<-list()
for(i in seq_len(nrow(family))){q<-family[i,]
 for(co in c('12M','20M')){
  d<-ag[ag$question==q$question&ag$cohort==co,];d$sex<-factor(d$sex);d$y<-d$function_mean;d$exposure<-d$pathology_mean
  eligible<-length(unique(d$strain))>=15&&length(unique(d$exposure))>=3&&sd(d$y)>0
  ans<-tryCatch({if(!eligible)stop('insufficient strains, exposure variation or outcome variance');f<-lm(form(d,exposure='exposure',adjust='sex'),d);r<-robust(f,'exposure',d$strain);names(r)<-c('estimate','se','low','high','p');list(r=r,status='ok')},error=function(e)list(r=c(estimate=NA,se=NA,low=NA,high=NA,p=1),status=conditionMessage(e)))
  res[[length(res)+1]]<-data.frame(question=q$question,cohort=co,n_cells=nrow(d),n_strains=length(unique(d$strain)),t(ans$r),status=ans$status,check.names=FALSE)
  if(ans$status=='ok'){
   for(st in unique(d$strain)){ds<-d[d$strain!=st,];ff<-lm(form(ds,exposure='exposure',adjust='sex'),ds);infl[[length(infl)+1]]<-data.frame(question=q$question,cohort=co,omitted_strain=st,estimate=coef(ff)['exposure'])}
   ds<-d[d$strain%in%rownames(K),];Z<-model.matrix(~0+factor(strain,levels=rownames(K)),ds);X<-model.matrix(form(ds,exposure='exposure',adjust='sex'),ds);j<-which(colnames(X)=='exposure');z<-tryCatch({f<-mixed.solve(ds$y,Z=Z,K=K,X=X,SE=TRUE);c(estimate=f$beta[j],se=f$beta.SE[j])},error=function(e)c(estimate=NA,se=NA));names(z)<-c('estimate','se');kin[[length(kin)+1]]<-data.frame(question=q$question,cohort=co,n_cells=nrow(ds),t(z),check.names=FALSE)
   # Independent within-cell resampling of physiology and pathology cohorts. This
   # describes aggregate sampling uncertainty; overlapping mice are not claimed independent evidence.
   vv<-src[src$question==q$question&src$cohort==co,];pp<-m[m$cohort==co,];if(q$sex_scope!='both')pp<-pp[pp$sex==q$sex_scope,]
   xx<-split(pp[[q$endpoint]],paste(pp$strain,pp$sex));yy<-split(vv$value,paste(vv$strain,vv$sex));keys<-paste(d$strain,d$sex)
   for(b in seq_len(200)){
    ds<-d;ds$exposure<-vapply(keys,function(k){x<-xx[[k]];mean(x[sample.int(length(x),length(x),replace=TRUE)])},numeric(1));ds$y<-vapply(keys,function(k){x<-yy[[k]];mean(x[sample.int(length(x),length(x),replace=TRUE)])},numeric(1));ff<-lm(form(ds,exposure='exposure',adjust='sex'),ds);boot[[length(boot)+1]]<-data.frame(question=q$question,cohort=co,replicate=b,estimate=coef(ff)['exposure'])
   }
  }
 }
 d<-ind[ind$question==q$question,];for(v in c('strain','sex','year'))d[[v]]<-factor(d[[v]]);d$sex_anatomy_conflict<-tolower(d$sex_anatomy_conflict)=='true';d$y<-d$value;d$exposure<-d$pathology
 eligible<-nrow(d)>=60&&length(unique(d$strain))>=5&&length(unique(d$exposure))>=2&&sum(d$exposure>0)>=10&&sum(d$exposure==0)>=10
 for(sens in c('primary','common_year','exclude_conflicts')){
  ds<-d;if(sens=='common_year')ds<-subset(ds,year=='7');if(sens=='exclude_conflicts')ds<-subset(ds,!sex_anatomy_conflict);ds<-droplevels(ds)
  ans<-tryCatch({if(!eligible||nrow(ds)<60||length(unique(ds$exposure))<2)stop('insufficient exact-age matched mice or positive/negative outcomes');f<-lm(form(ds,exposure=c('exposure','age20')),ds);z<-robust(f,'exposure');if(any(!is.finite(z)))stop('nonestimable or singular uncertainty');names(z)<-c('estimate','se','low','high','p');list(r=z,status='ok')},error=function(e)list(r=c(estimate=NA,se=NA,low=NA,high=NA,p=1),status=conditionMessage(e)))
  ir[[length(ir)+1]]<-data.frame(question=q$question,sensitivity=sens,n=nrow(ds),n_strains=length(unique(ds$strain)),positive=sum(ds$exposure>0),t(ans$r),status=ans$status,linkage='provisional exact ID, strain, sex and protocol age; assay dates unavailable',check.names=FALSE)
 }
 cat(q$question,'complete\n');flush.console()
}
x<-do.call(rbind,res);x$q<-p.adjust(x$p,'BH');write(x,'function_aggregate_models.tsv');x<-do.call(rbind,ir);x$q<-NA;x$q[x$sensitivity=='primary']<-p.adjust(x$p[x$sensitivity=='primary'],'BH');write(x,'function_individual_models.tsv');write(do.call(rbind,infl),'function_aggregate_influence.tsv');write(do.call(rbind,kin),'function_aggregate_kinship.tsv');write(do.call(rbind,boot),'function_aggregate_sampling_bootstrap.tsv');capture.output(sessionInfo(),file=file.path(o,'R_session_function.txt'))
