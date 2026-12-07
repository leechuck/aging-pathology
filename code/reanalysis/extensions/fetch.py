"""Explicit online acquisition; archived responses are used offline by analyses."""
from pathlib import Path
import urllib.request,concurrent.futures,json,hashlib,datetime
root=Path(__file__).resolve().parents[3]; out=root/'code/data/sources/extensions';out.mkdir(exist_ok=True)
projects=['Yuan1','Yuan3','Korstanje1','Seburn2','Ackert1','Xing1']
urls=[]
for p in projects:
 for suffix,name in [('dataset',p+'.csv'),('publications',p+'_publications.json')]:urls.append((name,f'https://phenome.jax.org/api/projects/{p}/{suffix}'))
 urls.extend([(p+'_measures.json',f'https://phenome.jax.org/api/pheno/measureinfo/{p}'),(p+'_protocol.html',f'https://phenome.jax.org/projects/{p}/protocol')])
def fetch(kv):
 name,url=kv;d={'file':name,'url':url,'retrieved':datetime.datetime.now(datetime.timezone.utc).isoformat()}
 try:
  with urllib.request.urlopen(url,timeout=40) as r:b=r.read();d['http_status']=r.status
  (out/name).write_bytes(b);d.update(bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),status='downloaded')
 except Exception as e:d.update(status='failed',error=str(e))
 print(name,d['status'],flush=True);return d
with concurrent.futures.ThreadPoolExecutor(4) as pool:r=list(pool.map(fetch,urls))
(out/'retrieval.json').write_text(json.dumps(r,indent=2))
