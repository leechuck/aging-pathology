"""Check GEMMA's documented finer optimization grid on preserved failed nulls."""
from pathlib import Path
import subprocess,time,json
import pandas as pd,numpy as np
models=['bone_fibro_osseous_12M','extra_cardiac_mineralization_12M','lymphoma_direct_12M']
rows=[]
for model in models:
 folder=Path('work/association/primary/chr1')/model;src=folder/'null_000000_000999';out=src/'retry_region100';out.mkdir(exist_ok=True)
 cmd=['gemma','-g',str(folder/'genotypes.txt.gz'),'-p',str(src/'phenotype.txt'),'-k',str(folder/'kinship.txt'),'-widv',str(folder/'weights.txt'),'-lmm','2','-maf','0','-hwe','0','-region','100','-o','retry','-outdir',str(out)]
 start=time.time()
 with (out/'stdout.log').open('w') as f:subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,check=True)
 before=pd.read_csv(src/'bootstrap.assoc.txt',sep='\t');after=pd.read_csv(out/'retry.assoc.txt',sep='\t');assert before.rs.equals(after.rs)
 row=dict(model=model,n_markers=len(after),before_nonfinite=int((~np.isfinite(before.p_lrt)).sum()),after_nonfinite=int((~np.isfinite(after.p_lrt)).sum()),elapsed=time.time()-start,min_p=float(after.p_lrt.min()),command=cmd)
 rows.append(row);print(json.dumps(row),flush=True)
Path('work/null_retry_validation.json').write_text(json.dumps(rows,indent=2)+'\n')
