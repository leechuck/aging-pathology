"""Recreate the candidate interval using pinned GRCm39 Ensembl lookup metadata."""
from pathlib import Path
import json,subprocess,hashlib
r=Path(__file__).resolve().parents[2];out=r/'code/data/genomics';out.mkdir(exist_ok=True)
j=json.loads((out/'metadata/Abcc6_lookup.json').read_text())
assert j['assembly_name']=='GRCm39'
region=f"{j['seq_region_name']}:{j['start']}-{j['end']}"
url='http://ftp.ebi.ac.uk/pub/databases/mousegenomes/REL-2112-v8-SNPs_Indels/mgp_REL2021_snps.vcf.gz'
local=out/'mgp_REL2021_snps.vcf.gz';source=str(local) if local.exists() and (out/(local.name+'.provenance.json')).exists() and json.loads((out/(local.name+'.provenance.json')).read_text()).get('status')=='verified' else url
cmd=['bcftools','view','-r',region,'-Oz','-o',str(out/'Abcc6.snps.vcf.gz'),source]
subprocess.run(cmd,cwd=out,check=True)
b=(out/'Abcc6.snps.vcf.gz').read_bytes()
(out/'Abcc6.extraction.json').write_text(json.dumps(dict(command=cmd,region=region,source=source,sha256=hashlib.sha256(b).hexdigest(),bcftools=subprocess.check_output(['bcftools','--version'],text=True).splitlines()[0]),indent=2)+'\n')
