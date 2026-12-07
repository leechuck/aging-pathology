from pathlib import Path
import pandas as pd,urllib.request,hashlib,json,datetime
p=Path(__file__).resolve().parents[1];dest=p/'data/sources'
cols=pd.read_csv(dest/'snp_probe.csv',nrows=0).columns
strains=set(pd.read_csv(p/'results/reanalysis/mice.tsv',sep='\t').strain)
mapping={c.split('::')[0]:c.split('::')[1] for c in cols if '::' in c}
# Exact names only; no substitution of neighbouring substrains.
ids=[mapping[s] for s in sorted(strains) if s in mapping]
u='https://phenome.jax.org/api/snpdata?dataset=CGD-MDA1&region=all&strains='+','.join(ids)
r=urllib.request.urlopen(u,timeout=300).read();(dest/'CGD-MDA1.csv').write_bytes(r)
(dest/'CGD-MDA1_provenance.json').write_text(json.dumps(dict(url=u,retrieved=datetime.datetime.now(datetime.timezone.utc).isoformat(),sha256=hashlib.sha256(r).hexdigest(),matched=sorted(strains&mapping.keys()),unmatched=sorted(strains-mapping.keys())),indent=2))
print(len(r),'bytes',len(ids),'exact strains',flush=True)
