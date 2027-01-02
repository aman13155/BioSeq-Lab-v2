"""Low-volume live audit of nine adapter paths with raw response provenance. No BLAST contacts."""
import json,sys,time,threading,re,datetime,urllib.parse
from pathlib import Path
from app import databases as db
from Bio import Entrez
out=Path('v14-databases');out.mkdir(exist_ok=True)
original_get=db.http_get;original_entrez=db._entrez_json
lock=threading.Lock();last={};trace=[];gene='';number=0
def record(kind,key,data=None,error=None):
 global number
 with lock:
  number+=1;n=number
  path=out/f'{gene}_{n:03}.raw'
  if data is not None:path.write_bytes(data)
  trace.append(dict(gene=gene,kind=kind,key=key,raw=path.name if data is not None else None,error=error,utc=datetime.datetime.now(datetime.timezone.utc).isoformat()))
def rate(host):
 with lock:
  t=max(time.monotonic(),last.get(host,0)+.5);last[host]=t
 time.sleep(max(0,t-time.monotonic()))
def get(url,*a,**kw):
 rate(urllib.parse.urlparse(url).hostname)
 try:b=original_get(url,*a,**kw)
 except Exception as e:record('http',url,error=repr(e));raise
 record('http',url,b);return b
def ej(fn,**kw):
 rate('ncbi-eutils');query=dict(kw)
 try:d=original_entrez(fn,**kw)
 except Exception as e:record('entrez',{'function':fn.__name__,'query':query},error=repr(e));raise
 record('entrez',{'function':fn.__name__,'query':query},json.dumps(d).encode());return d
db.http_get=get;db._entrez_json=ej
# Three predeclared new complete lookups; five prior-public symbols included in the reporting cohort with two archived records.
for gene in ('TP53','PTEN','KRAS'):
 t=time.perf_counter()
 r=db.run_lookup(symbol=gene,taxid='9606')
 (out/f'{gene}_lookup.json').write_text(json.dumps(r,indent=2))
 (out/'trace.json').write_text(json.dumps(trace,indent=2))
 print(gene,time.perf_counter()-t,{k:v['status'] for k,v in r['sources'].items()},flush=True)
 time.sleep(2)
