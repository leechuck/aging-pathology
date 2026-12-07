"""Replay saved GEMMA model inputs in a separate directory without genome VCFs.

A chromosome-restricted run validates only that chromosome. Omit --chrom for a
full 19-chromosome replay. Expected outputs are copied before fitting; commands
run from the isolated replay directory and reference only copied inputs.
"""
import argparse,hashlib,json,shutil,subprocess,os,re
from pathlib import Path
import numpy as np
import pandas as pd

p=argparse.ArgumentParser();p.add_argument('--chrom',type=int);p.add_argument('--out',type=Path,required=True);p.add_argument('--match-blas',action='store_true');a=p.parse_args()
source=Path('work/association/corrected');out=a.out.resolve();out.mkdir(parents=True,exist_ok=True)
gates=pd.read_csv('work/phenotypes/phenotype_gates.tsv',sep='\t')
families=sorted(gates.loc[(gates.sensitivity=='primary')&gates.eligible,'phenotype'])
chromosomes=[a.chrom] if a.chrom else list(range(1,20))
assert all(1<=c<=19 for c in chromosomes)
input_names=['genotypes.txt.gz','phenotype.txt','weights.txt','kinship.txt','phenotype_order.tsv','pattern_mapping.tsv','genotypes.whitened.txt','y.whitened.txt','covariates.whitened.txt','eigenvectors.txt','eigenvalues.txt','whitening_rotation.txt','kinship.centered.txt','kinship.effective.txt','scan.command.json']
manifest=[];checks=[]
for c in chromosomes:
    for family in families:
        src=source/f'chr{c}'/family;relative=Path('inputs')/f'chr{c}'/family;dst=out/relative;dst.mkdir(parents=True,exist_ok=True)
        for name in input_names+['scan.assoc.txt','scan.log.txt']:
            target=dst/(name if name!='scan.assoc.txt' else 'expected.assoc.txt')
            shutil.copy2(src/name,target)
            manifest.append(dict(path=str(target.relative_to(out)),sha256=hashlib.sha256(target.read_bytes()).hexdigest()))
        result=Path('outputs')/f'chr{c}'/family;(out/result).mkdir(parents=True,exist_ok=True)
        cmd=json.loads((dst/'scan.command.json').read_text())
        assert '-widv' not in cmd and '-notsnp' in cmd
        for flag in ['-g','-p','-c','-u','-d']:
            pos=cmd.index(flag)+1;cmd[pos]=str(relative/Path(cmd[pos]).name)
        cmd[cmd.index('-outdir')+1]=str(result);cmd[cmd.index('-o')+1]='replay'
        env=dict(os.environ)
        if a.match_blas:
            match=re.search(r'^##   arch\s*= ([A-Za-z0-9_-]+)$',(dst/'scan.log.txt').read_text(),re.M)
            assert match,'Missing source BLAS kernel identity'
            env['OPENBLAS_CORETYPE']=match[1]
        with (out/result/'stdout.log').open('w') as log:subprocess.run(cmd,cwd=out,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
        if a.match_blas:
            actual_arch=re.search(r'^##   arch\s*= ([A-Za-z0-9_-]+)$',(out/result/'replay.log.txt').read_text(),re.M)
            assert actual_arch and actual_arch[1]==match[1], 'Requested BLAS kernel was not used'
        expected=pd.read_csv(dst/'expected.assoc.txt',sep='\t');actual=pd.read_csv(out/result/'replay.assoc.txt',sep='\t')
        assert list(expected.columns)==list(actual.columns) and expected.shape==actual.shape
        failures=[];differences={}
        for col in expected:
            if pd.api.types.is_numeric_dtype(expected[col]):
                atol=1e-8 if col in ['beta','se'] else 1e-12
                differences[col]=float(np.nanmax(np.abs(expected[col]-actual[col])))
                if not np.allclose(expected[col],actual[col],rtol=1e-6,atol=atol,equal_nan=True):failures.append(col)
            else:assert expected[col].equals(actual[col]),(c,family,col)
        checks.append(dict(blas_coretype=env.get('OPENBLAS_CORETYPE','automatic'),relative_tolerance=1e-6,absolute_tolerance=1e-12,chrom=c,phenotype=family,n_partitions=len(actual),all_columns_match=not failures,failed_columns=failures,max_absolute_differences=differences,effect_absolute_tolerance=1e-8,command=cmd,
                           byte_identical=(dst/'expected.assoc.txt').read_bytes()==(out/result/'replay.assoc.txt').read_bytes()))
(out/'input_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
(out/'validation.json').write_text(json.dumps(dict(scope='full' if not a.chrom else 'single_chromosome',chromosomes=chromosomes,models=len(checks),checks=checks),indent=2)+'\n')
assert all(c['all_columns_match'] for c in checks),[(c['phenotype'],c['failed_columns']) for c in checks if c['failed_columns']]
print(f'PASS: {len(checks)} models replayed from copied inputs; all output columns agree within the recorded tolerance.')
