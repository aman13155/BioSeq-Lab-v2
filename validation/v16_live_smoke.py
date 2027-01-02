import urllib.request,urllib.error,time,json,hashlib
from pathlib import Path
out=Path('v16-live');out.mkdir(exist_ok=True);base='https://t2-s0kd.onrender.com';checks=[];contacts=[]
def request(path,body=None):
 t=time.monotonic();d=json.dumps(body).encode() if body is not None else None
 try:
  q=urllib.request.Request(base+path,data=d,headers={'Content-Type':'application/json','User-Agent':'BioSeq release smoke validation'})
  with urllib.request.urlopen(q,timeout=60) as r:status=r.status;raw=r.read()
 except urllib.error.HTTPError as e:status=e.code;raw=e.read()
 contacts.append(dict(path=path,status=status,elapsed=time.monotonic()-t,sha256=hashlib.sha256(raw).hexdigest()))
 (out/f'response_{len(contacts):02}.txt').write_bytes(raw)
 (out/'contacts.json').write_text(json.dumps(contacts,indent=2));return status,raw
def check(name,cond):
 checks.append(dict(name=name,passed=bool(cond)));(out/'checks.json').write_text(json.dumps(checks,indent=2));assert cond,name
for i in range(8):
 try:
  st,raw=request('/openapi.json')
  if st==200 and json.loads(raw)['info']['version']=='2.2.7':break
 except Exception as e:
  contacts.append(dict(path='/openapi.json',error=repr(e)));(out/'contacts.json').write_text(json.dumps(contacts,indent=2))
 time.sleep(15)
else:raise RuntimeError('2.2.7 not observed')
check('version',json.loads(raw)['info']['version']=='2.2.7')
st,raw=request('/api/health');check('health',st==200 and json.loads(raw)['status']=='ok')
st,raw=request('/');check('page RCMS',st==200 and b'Experimental multiscale CpG candidates' in raw and b'app.js?v=2.2.7' in raw)
for profile,n in [('ucsc',500),('nmi',1000)]:
 st,raw=request('/api/rcms',{'sequence':'CG'*(n//2),'profile':profile});x=json.loads(raw);check(profile+' exact interval',st==200 and x['experimental'] and x['intervals']==[{'start':1,'end':n,'length':n}])
st,raw=request('/api/rcms',{'sequence':'N'*1000,'profile':'nmi'});check('reject ambiguity',st==400)
st,raw=request('/api/dna',{'sequence':'ACGT'*150});check('legacy DNA calculator',st==200 and 'cpg_islands' in json.loads(raw))
print('passed',len(checks))
