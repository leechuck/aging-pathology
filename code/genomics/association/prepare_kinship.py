"""Build LD-pruned genome-wide and LOCO covariance matrices with PLINK 2.

Run chromosome tasks after complete-call MGP filtering; run combine only when
all 19 tasks succeeded. All subprocess commands are logged verbatim.
"""
import argparse
import json
from pathlib import Path
import subprocess

p=argparse.ArgumentParser();p.add_argument('--chrom',type=int);p.add_argument('--combine',action='store_true');a=p.parse_args()
root=Path('work/kinship');root.mkdir(parents=True,exist_ok=True)
commands=[]
def run(cmd):
    commands.append(cmd)
    print(' '.join(cmd),flush=True)
    subprocess.run(cmd,check=True)
base=['plink2','--chr-set','19','--threads','2','--memory','6000']
if a.chrom:
    assert 1<=a.chrom<=19
    prefix=root/f'chr{a.chrom}'
    run(base+['--bcf',f'work/mgp/chr{a.chrom}.bcf','--double-id',
              '--set-all-var-ids','@:#:$r:$a','--make-pgen','--out',str(prefix)])
    run(base+['--pfile',str(prefix),'--maf','0.05','--indep-pairwise','1000kb','1','0.2',
              '--bad-ld','--out',str(prefix)])
    keep=Path(str(prefix)+'.prune.in')
    assert keep.stat().st_size>0,'No kinship markers retained'
    run(base+['--pfile',str(prefix),'--extract',str(keep),'--export','vcf','bgz','id-paste=iid',
              '--out',str(prefix)+'.pruned'])
    tag=f'chr{a.chrom}'
elif a.combine:
    files=[root/f'chr{c}.pruned.vcf.gz' for c in range(1,20)]
    for f in files:assert f.exists(),f
    run(['bcftools','concat','-Oz','-o',str(root/'pruned.vcf.gz')]+list(map(str,files)))
    run(base+['--vcf',str(root/'pruned.vcf.gz'),'--double-id','--make-pgen','--out',str(root/'pruned')])
    for c in [0]+list(range(1,20)):
        exclude=['--not-chr',str(c)] if c else []
        run(base+['--pfile',str(root/'pruned')]+exclude+
            ['--make-rel','cov','square','--bad-freqs','--out',str(root/f'loco{c}')])
    tag='combine'
else:p.error('specify --chrom or --combine')
(root/f'{tag}.commands.json').write_text(json.dumps(commands,indent=2)+'\n')
