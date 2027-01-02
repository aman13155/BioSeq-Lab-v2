import json,sys
from fastapi.testclient import TestClient
from app.main import app
from app.rcms import predict
client=TestClient(app);checks=[]
def c(name,condition):
 assert condition,name;checks.append(name)
c('version',client.get('/openapi.json').json()['info']['version']=='2.2.7')
c('health',client.get('/api/health').status_code==200)
c('page', 'Experimental multiscale CpG candidates' in client.get('/').text)
c('frontend revision','app.js?v=2.2.7' in client.get('/').text)
for profile,w,t,g,l,n in [('ucsc',(2,2,0),.5,100,200,500),('nmi',(0,1,3),.1,250,1,1000)]:
 for s in ['CG'*(n//2),'A'*n,'ACGT'*500, 'A'*500+'CG'*500+'T'*500]:
  data=client.post('/api/rcms',json=dict(sequence=s,profile=profile));c(profile+' status '+str(len(s)),data.status_code==200);x=data.json();v=[(a['start']-1,a['end']) for a in x['intervals']]
  c(profile+' exact coordinates',v==predict(s,w,t,g,l));c(profile+' disclosure',x['experimental'] and x['coordinate_system']=='1-based inclusive' and 'not methylation' in x['warning'])
 for s in ['ACGT','N'*n,'U'*n,'>one\nCG\n>two\nCG','A'*100001]:
  c(profile+' reject',client.post('/api/rcms',json=dict(sequence=s,profile=profile)).status_code==400)
 c(profile+' FASTA handling',client.post('/api/rcms',json=dict(sequence='>test\n'+'cg'*(n//2),profile=profile)).status_code==200)
c('invalid profile',client.post('/api/rcms',json={'sequence':'CG'*500,'profile':'wrong'}).status_code==422)
c('default DNA calculation unaffected',client.post('/api/dna',json={'sequence':'ACGT'*150}).status_code==200)
c('default analysis unaffected',client.post('/api/analyze',json={'sequence':'ACGT'*150}).status_code==200)
json.dump({'passed':len(checks),'checks':checks},open(sys.argv[1],'w'),indent=2);print(len(checks))
