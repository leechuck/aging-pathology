"""Portable entry point. Run long full workflows in the background on local hosts."""
from pathlib import Path
import argparse,subprocess,datetime,json,sys
p=Path(__file__).resolve().parents[2];o=p/'code/results/reanalysis';o.mkdir(exist_ok=True)
stages={
 'prepare':['python3','code/reanalysis/prepare.py'],
 'enrichment':['python3','code/reanalysis/enrichment.py'],
 'anatomy':['python3','code/reanalysis/anatomy_scope.py'],
 'age':['Rscript','code/reanalysis/age_severity.R'],
 'reasoner':['groovy','code/reanalysis/reasoner.groovy',str(p)],
 'semantics':['python3','code/reanalysis/semantics.py'],
 'age_sensitivity':['Rscript','code/reanalysis/age_sensitivity.R'],
 'ordinal_diagnostics':['Rscript','code/reanalysis/ordinal_diagnostics.R'],
 'burden':['Rscript','code/reanalysis/burden.R'],
 'profiles':['Rscript','code/reanalysis/profiles.R'],
 'profile_sensitivity':['Rscript','code/reanalysis/profile_sensitivity.R'],
 'cooccurrence':['Rscript','code/reanalysis/cooccurrence.R'],
 'genotypes':['python3','code/reanalysis/genotypes.py'],
 'genetics':['Rscript','code/reanalysis/genetics.R'],
 'genetic_sensitivity':['Rscript','code/reanalysis/genetic_sensitivity.R'],
 'lifespan':['Rscript','code/reanalysis/lifespan.R'],
 'tables':['python3','code/reanalysis/tables.py'],
 'figures':['python3','code/reanalysis/figures.py'],
 'atlas':['python3','code/reanalysis/atlas.py'],
 'provenance':['python3','code/reanalysis/provenance.py'],
 'validate':['python3','code/reanalysis/validate.py'],
 'paper':['python3','code/reanalysis/build_paper.py']}
a=argparse.ArgumentParser(description=__doc__);a.add_argument('--all',action='store_true');a.add_argument('--stage',choices=list(stages),action='append');args=a.parse_args()
if not(args.all or args.stage):a.print_help();sys.exit(0)
import os
env=os.environ.copy();env.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1');selected=list(stages) if args.all else args.stage;manifest=[]
for stage in selected:
 cmd=stages[stage];entry=dict(stage=stage,command=cmd,start=datetime.datetime.now(datetime.timezone.utc).isoformat());print('Starting',stage,flush=True)
 with (o/(stage+'.log')).open('w') as log:r=subprocess.run(cmd,cwd=p,env=env,stdout=log,stderr=subprocess.STDOUT)
 entry.update(returncode=r.returncode,end=datetime.datetime.now(datetime.timezone.utc).isoformat());manifest.append(entry);
 with (o/'run_history.jsonl').open('a') as history:history.write(json.dumps(entry)+'\n')
 (o/'run_manifest.json').write_text(json.dumps(manifest,indent=2))
 if r.returncode:raise SystemExit(f'{stage} failed; see {o/(stage+".log")}')
print('Selected stages completed.',flush=True)
