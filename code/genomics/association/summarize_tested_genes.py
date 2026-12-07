"""Assemble phenotype-specific gene-body backgrounds after all 19 chromosomes."""
from pathlib import Path
import hashlib,json
import pandas as pd
root=Path('work/tested-genes');out=root/'summary';out.mkdir(exist_ok=True)
gates=pd.read_csv('work/phenotypes/phenotype_gates.tsv',sep='\t')
families=sorted(gates.loc[(gates.sensitivity=='primary')&gates.eligible,'phenotype'])
rows=[];manifest={}
for family in families:
 frames=[]
 for chrom in range(1,20):
  folder=root/f'chr{chrom}';meta=json.loads((folder/'provenance.json').read_text())
  assert meta['assembly']=='GRCm39' and meta['ensembl_release']==113
  for name,digest in meta['source_hashes'].items():
   assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==digest,name
  path=folder/f'{family}.tested_genes.tsv';t=pd.read_csv(path,sep='\t')
  assert (t.chrom==chrom).all() and (t.n_tested_variants>0).all()
  expected=next(x['n_tested_genes'] for x in meta['models'] if x['phenotype']==family)
  assert len(t)==expected
  frames.append(t);manifest[str(path)]=hashlib.sha256(path.read_bytes()).hexdigest()
 merged=pd.concat(frames,ignore_index=True);assert not merged.gene_id.duplicated().any()
 merged.to_csv(out/f'{family}.tsv',sep='\t',index=False)
 rows.append(dict(phenotype=family,n_tested_genes=len(merged),chromosomes=19))
pd.DataFrame(rows).to_csv(out/'background_sizes.tsv',sep='\t',index=False)
(out/'input_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
print(pd.DataFrame(rows).to_string(index=False))
