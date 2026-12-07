"""Offline extension workflow. Run from any directory; source data must be present."""
from pathlib import Path
import sys,subprocess,os,json,datetime,hashlib,platform
R=Path(__file__).resolve().parents[3];O=R/'code/results/extensions';O.mkdir(exist_ok=True,parents=True)
env=os.environ.copy();env.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
commands=[('upstream_prepare',[sys.executable,'code/reanalysis/prepare.py']),('anatomy',[sys.executable,'code/reanalysis/anatomy_scope.py']),('prepare',[sys.executable,'code/reanalysis/extensions/prepare.py']),('function_prepare',[sys.executable,'code/reanalysis/extensions/function_prepare.py']),('age_pairs',['Rscript','code/reanalysis/extensions/age_pairs.R']),('lifespan_relative',['Rscript','code/reanalysis/extensions/lifespan_relative.R']),('function_models',['Rscript','code/reanalysis/extensions/function_models.R']),('validate',[sys.executable,'code/reanalysis/extensions/validate.py']),('report',[sys.executable,'code/reanalysis/extensions/report.py'])]
history=[]
for stage,cmd in commands:
 entry={'stage':stage,'command':cmd,'started':datetime.datetime.now(datetime.timezone.utc).isoformat()};print('Starting',stage,flush=True)
 with (O/(stage+'.log')).open('w') as log:p=subprocess.run(cmd,cwd=R,env=env,stdout=log,stderr=subprocess.STDOUT)
 entry.update(returncode=p.returncode,finished=datetime.datetime.now(datetime.timezone.utc).isoformat());history.append(entry);(O/'run_manifest.json').write_text(json.dumps(history,indent=2))
 if p.returncode:raise SystemExit(f'{stage} failed: {O/(stage+".log")}')
files=list((R/'code/reanalysis/extensions').glob('*'))+list((R/'code/data').glob('*'))+list((R/'code/data/sources/extensions').glob('*'))+[R/'code/data/sources/Yuan2.csv',R/'code/results/reanalysis/kinship_matrix.tsv',R/'code/reanalysis/prepare.py',R/'code/reanalysis/age_helpers.R',R/'code/reanalysis/anatomy_scope.py',R/'review/upstream/PAMT.owl']
inputs={str(f.relative_to(R)):hashlib.sha256(f.read_bytes()).hexdigest() for f in files if f.is_file()}
(O/'provenance.json').write_text(json.dumps({'python':sys.version,'platform':platform.platform(),'input_sha256':inputs,'run_manifest':'run_manifest.json'},indent=2));print('All stages completed.',flush=True)
