import json,time,urllib.request,urllib.error
from pathlib import Path
from datetime import datetime,timezone
P=Path(__file__).resolve().parent
BASE='https://t2-s0kd.onrender.com'
def req(path,payload=None):
    start=time.monotonic()
    q=urllib.request.Request(BASE+path, data=json.dumps(payload).encode() if payload is not None else None,headers={'Content-Type':'application/json','User-Agent':'BioSeqLab-author-validation/2.2'})
    try:
        with urllib.request.urlopen(q,timeout=40) as r: code=r.status; raw=r.read()
    except urllib.error.HTTPError as e: code=e.code;raw=e.read()
    try: body=json.loads(raw)
    except Exception: body=raw.decode('utf-8','replace')
    return code,body,round(time.monotonic()-start,3)
def save(n,x): (P/n).write_text(json.dumps(x,indent=2))
def check(name,route,payload,expected,verify):
    try:
        s,b,t=req(route,payload); ok=s==expected and verify(b)
        row=dict(name=name,route=route,input=payload,http=s,elapsed_s=t,passed=ok,result=b if route!='/' else {'length':len(b)})
    except Exception as exc: row=dict(name=name,route=route,input=payload,passed=False,error=str(exc))
    rows.append(row);print(name,row.get('http'),row['passed'],flush=True)
rows=[]
s,b,t=req('/openapi.json')
assert s==200 and b['info']['version']=='2.2.6',str(b.get('info') if isinstance(b,dict) else b[:100])
save('openapi_2_2_6.json',b)
check('homepage served','/',None,200,lambda b:'BioSeq Lab' in b)
check('health','/api/health',None,200,lambda b:b['status']=='ok')
check('samples','/api/samples',None,200,lambda b:bool(b['dna']) and bool(b['protein']))
seq='ATG'+'GCT'*30+'TAA'
check('DNA analysis','/api/analyze',{'sequence':seq,'seq_type':'DNA','min_orf':75},200,lambda b:isinstance(b,dict) and b.get('qc',{}).get('length')==96)
check('DNA calculation','/api/dna',{'sequence':seq},200,lambda b:isinstance(b,dict) and bool(b))
check('region calculation','/api/dna',{'sequence':seq,'start':2,'end':20},200,lambda b:isinstance(b,dict))
check('multiple FASTA rejected','/api/analyze',{'sequence':'>a\nACGTACGTACGT\n>b\nACGTACGTACGT'},400,lambda b:'Multiple FASTA' in str(b))
check('unsupported punctuation rejected','/api/analyze',{'sequence':'ACGT!ACGTACGT'},400,lambda b:'Unsupported sequence symbol' in str(b))
check('ambiguous DNA','/api/analyze',{'sequence':'ACGTACGTACGN','seq_type':'DNA'},200,lambda b: b.get('qc',{}).get('molecular_weight') is None)
check('invalid BLAST rejected','/api/blast',{'sequence':'ACGT!ACGTACGT','seq_type':'DNA'},400,lambda b:'Unsupported sequence symbol' in str(b))
check('unknown job','/api/jobs/nonexistent-authorcheck',None,404,lambda b:'Unknown or expired' in str(b))
check('empty lookup rejected','/api/lookup',{},400,lambda b:'Provide' in str(b))
check('invalid structure accession','/api/structure/invalid',None,400,lambda b:'Invalid' in str(b))
check('short protein rejected for folding','/api/predict',{'sequence':'MKT'},400,lambda b:bool(b))
check('API version','/openapi.json',None,200,lambda b:b['info']['version']=='2.2.6')
save('smoke_results_2_2_6.json',{'utc':datetime.now(timezone.utc).isoformat(),'base':BASE,'rows':rows})
assert len(rows)==15 and all(r['passed'] for r in rows)
