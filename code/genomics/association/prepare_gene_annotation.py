"""Fetch pinned Ensembl GRCm39 annotation and export gene coordinates.

Coordinates are 1-based inclusive. This prepares annotation, not causal gene
assignments or enrichment candidates. Run on an IBEX compute node.
"""
from pathlib import Path
import csv,gzip,hashlib,json,re,subprocess,datetime
out=Path('work/annotation');out.mkdir(parents=True,exist_ok=True)
base='https://ftp.ensembl.org/pub/release-113/gtf/mus_musculus/'
name='Mus_musculus.GRCm39.113.gtf.gz'
for filename in ['CHECKSUMS',name]:
 path=out/filename
 if not path.exists():
  partial=path.with_suffix(path.suffix+'.partial')
  subprocess.run(['curl','--fail','--location','--retry','4','--connect-timeout','30',
                  '--max-time','900','--output',str(partial),base+filename],check=True)
  partial.replace(path)
checks=(out/'CHECKSUMS').read_text().splitlines()
expected=[line.split() for line in checks if line.split() and line.split()[-1]==name]
assert len(expected)==1, 'Missing publisher checksum'
actual=subprocess.check_output(['sum','-r',str(out/name)],text=True).split()
assert actual[:2]==expected[0][:2],(actual[:2],expected[0][:2])
rows=[];headers=[]
with gzip.open(out/name,'rt') as source:
 for line in source:
  if line.startswith('#'):
   headers.append(line.rstrip());continue
  chrom,source_name,feature,start,end,score,strand,frame,attributes=line.rstrip().split('\t')
  if feature!='gene':continue
  attrs=dict(re.findall(r'(\w+) "([^"]*)";',attributes))
  rows.append(dict(chrom=chrom,start=int(start),end=int(end),strand=strand,
    gene_id=attrs['gene_id'],gene_version=attrs.get('gene_version',''),
    gene_name=attrs.get('gene_name',''),gene_biotype=attrs.get('gene_biotype',''),source=source_name))
assert any('GRCm39' in h for h in headers)
assert len(rows)>50000 and len({r['gene_id'] for r in rows})==len(rows)
assert all(r['start']<=r['end'] for r in rows)
with (out/'genes.tsv').open('w') as f:
 writer=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');writer.writeheader();writer.writerows(rows)
meta=dict(source_url=base+name,release=113,assembly='GRCm39',coordinate_convention='1-based inclusive',
 retrieved_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),n_genes=len(rows),
 publisher_checksum_verified=True,publisher_checksum=expected[0][:2],headers=headers,
 sha256={f:hashlib.sha256((out/f).read_bytes()).hexdigest() for f in [name,'CHECKSUMS','genes.tsv']})
(out/'provenance.json').write_text(json.dumps(meta,indent=2)+'\n');print(json.dumps(meta))
