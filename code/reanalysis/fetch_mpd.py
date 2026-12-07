from pathlib import Path
import urllib.request,json,concurrent.futures
from bs4 import BeautifulSoup
O=Path(__file__).resolve().parents[1]/'data/sources'
urls={'Sundberg1.html':'https://phenome.jax.org/projects/Sundberg1','projects_yuan.json':'https://phenome.jax.org/api/projects?investigator=Yuan','Sundberg1_metadata.json':'https://phenome.jax.org/api/projects?projsym=Sundberg1','mpd_api.html':'https://phenome.jax.org/about/api'}
def fetch(kv):
 name,url=kv
 try:
  b=urllib.request.urlopen(url,timeout=25).read();(O/name).write_bytes(b)
  if name.endswith('html'):
   soup=BeautifulSoup(b,'html.parser');print(name,[(a.get_text(' ',strip=True),a.get('href')) for a in soup.find_all('a') if any(s in (a.get('href','')+' '+a.get_text()).lower() for s in ['sundberg','download','surviv','life'])],flush=True)
  else:print(name,b[:1500].decode(),flush=True)
  return {'url':url,'file':name,'status':'ok'}
 except Exception as e:return {'url':url,'status':str(e)}
r=list(concurrent.futures.ThreadPoolExecutor(4).map(fetch,urls.items()));(O/'retrieval_initial.json').write_text(json.dumps(r,indent=2));print(r)
