# Refit only nonconvergent deletion diagnostics after increasing the iteration budget.
# Full run.py cooccurrence stage now applies the identical fallback automatically.
a<-commandArgs(FALSE);root<-normalizePath(file.path(dirname(sub('--file=','',a[grepl('^--file=',a)])),'../..'));lines<-readLines(file.path(root,'code/reanalysis/cooccurrence.R'));end<-which(grepl('^for\\(pair',lines))[1]-1;eval(parse(text=lines[seq_len(end)]))
s<-read.delim(file.path(o,'cooccurrence_stability.tsv'),check.names=FALSE)
for(i in which(s$converged!=1)){d<-pairdata(s$a[i],s$b[i]);rr<-fit(droplevels(d[d$strain!=s$omitted_strain[i],]));for(v in names(rr))s[i,v]<-rr[v];cat(s$omitted_strain[i],rr['converged'],'\n');flush.console()}
write(s,'cooccurrence_stability.tsv')
