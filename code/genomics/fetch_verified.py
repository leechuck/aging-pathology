"""Download large public genome files with resume and publisher checksum verification.
Run in background; output remains .part until checksum verification succeeds.
Python 3 standard library + curl. No sample inference or variant transformations.
"""
import argparse, concurrent.futures, datetime, hashlib, json, pathlib, subprocess, urllib.request

def digest(path, algorithm):
    h=hashlib.new(algorithm)
    with path.open('rb') as f:
        for block in iter(lambda:f.read(8*1024*1024),b''): h.update(block)
    return h.hexdigest()

def fetch(item, out):
    name=item['name']; dest=out/name; part=out/(name+'.part'); expected=item['md5']
    record=dict(item, started=datetime.datetime.now(datetime.timezone.utc).isoformat())
    (out/(name+'.provenance.json')).write_text(json.dumps(dict(record,status='downloading'),indent=2)+'\n')
    try:
        if dest.exists() and digest(dest,'md5')!=expected:
            if part.exists(): raise RuntimeError('Both invalid final and partial files exist; preserve both for inspection')
            dest.rename(part)
        if not dest.exists():
            for attempt in range(1,41):
                result=subprocess.run(['curl','--fail','--location','--silent','--show-error','--connect-timeout','30','--max-time','600','--continue-at','-','--output',str(part),item['url']])
                record['attempts']=attempt
                if result.returncode==0:
                    if digest(part,'md5')!=expected: raise RuntimeError('Completed transfer failed publisher MD5; partial file preserved')
                    part.rename(dest); break
            else: raise RuntimeError('Transfer attempts exhausted; partial file preserved')
        record.update(status='verified',bytes=dest.stat().st_size,sha256=digest(dest,'sha256'))
    except Exception as e:
        record.update(status='failed_or_partial',error=str(e),partial_bytes=part.stat().st_size if part.exists() else 0)
    record['finished']=datetime.datetime.now(datetime.timezone.utc).isoformat()
    (out/(name+'.provenance.json')).write_text(json.dumps(record,indent=2)+'\n')
    print(json.dumps(record),flush=True)
    return record['status']=='verified'

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('manifest');p.add_argument('destination');p.add_argument('--workers',type=int,default=2);a=p.parse_args()
    out=pathlib.Path(a.destination);out.mkdir(parents=True,exist_ok=True)
    items=json.loads(pathlib.Path(a.manifest).read_text())
    with concurrent.futures.ThreadPoolExecutor(a.workers) as pool: ok=list(pool.map(lambda x:fetch(x,out),items))
    raise SystemExit(0 if all(ok) else 1)
