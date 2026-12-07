from pathlib import Path
import hashlib,json,subprocess,sys,datetime,importlib
p=Path(__file__).resolve().parents[2];o=p/'code/results/reanalysis'
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
files={str(f.relative_to(p)):sha(f) for folder in [p/'code/data',p/'review/upstream',p/'code/reanalysis'] for f in folder.rglob('*') if f.is_file() and '__pycache__' not in str(f) and f.suffix not in ['.pyc']}
(o/'input_code_manifest.json').write_text(json.dumps(files,indent=2,sort_keys=True))
versions={'python':sys.version,'packages':{a:importlib.import_module(a).__version__ for a in ['numpy','pandas','scipy','networkx','rdflib','matplotlib']}}
for tool,args in {'R':['Rscript','--version'],'PLINK':['plink2','--version'],'Groovy':['groovy','--version'],'Java':['java','-version']}.items():
 r=subprocess.run(args,capture_output=True,text=True);versions[tool]=(r.stdout+r.stderr).strip()
r=subprocess.run(['Rscript','-e',".libPaths(c('code/vendor/Rlib',.libPaths()));p<-c('brglm2','ordinal','mgcv','vegan','permute','sandwich','survival','rrBLUP');cat(jsonlite::toJSON(setNames(lapply(p,function(x)as.character(packageVersion(x))),p),auto_unbox=TRUE))"],cwd=p,capture_output=True,text=True,check=True);versions['R_packages']=json.loads(r.stdout)
versions['HermiT']=json.loads((o/'owl_reasoner.json').read_text());versions['OntoFUNC_commit']='099da3f6e1bedd4224deaea04fec74738df3fc2e';versions['compiled_FUNC_sha256']=sha(p/'code/vendor/ontofunc/func/src/hypergeometric/category_test/func_hyper_categorytest');(o/'environment.json').write_text(json.dumps(versions,indent=2))
sources=json.loads((p/'code/data/sources/retrieval_initial.json').read_text())
for file,url in {'Yuan2.csv':'https://phenome.jax.org/phenomedoc?name=MPD_projdatasets%2FYuan2.csv','Yuan2_suppdata.xlsx':'https://phenome.jax.org/phenomedoc?name=Yuan2/Yuan2_suppdata.xlsx','Yuan2_supp.html':None,'Yuan2a.html':'https://phenome.jax.org/projects/Yuan2a','CGD-MDA1.csv':json.loads((p/'code/data/sources/CGD-MDA1_provenance.json').read_text())['url']}.items():sources.append(dict(file=file,url=url,status='downloaded'))
for r in sources:
 f=p/'code/data/sources'/r['file'];r.update(sha256=sha(f),bytes=f.stat().st_size)
(o/'source_manifest.json').write_text(json.dumps(sources,indent=2))
# Preserve the actual final tool arguments, including covariance and mean imputation.
g=p/'code/results/reanalysis/genetics';base=['plink2','--chr-set','19','--threads','2','--memory','2048'];commands=[base+['--vcf',str(g/'markers.vcf'),'--geno','0.05','--maf','0.05','--make-pgen','--out',str(g/'filtered')],base+['--pfile',str(g/'filtered'),'--indep-pairwise','1000kb','1','0.2','--bad-ld','--out',str(g/'pruned')],base+['--pfile',str(g/'filtered'),'--extract',str(g/'pruned.prune.in'),'--make-rel','cov','meanimpute','square','--bad-freqs','--out',str(g/'kinship')]];(g/'commands.json').write_text(json.dumps(commands,indent=2))
print('Input/code manifest:',len(files),'files; environment and external-source metadata written.')
