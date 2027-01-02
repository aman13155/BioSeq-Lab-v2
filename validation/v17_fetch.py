from pathlib import Path
import json,time,urllib.request,urllib.parse,subprocess,hashlib,sys
out=Path('v17-external');out.mkdir(exist_ok=True)
plan=json.load(open('validation/v17_plan.json'));(out/'plan.json').write_text(json.dumps(plan,indent=2))
log=[];last=0
def request(url,path):
 global last
 if path.exists():return json.loads(path.read_text())
 time.sleep(max(0,1.1-(time.monotonic()-last)))
 last=time.monotonic();t=time.time()
 try:
  req=urllib.request.Request(url,headers={'User-Agent':'BioSeq academic validation (low-frequency)'})
  with urllib.request.urlopen(req,timeout=25) as res:
   body=res.read();status=res.status
  path.write_bytes(body);log.append(dict(url=url,status=status,elapsed=time.time()-t,sha256=hashlib.sha256(body).hexdigest()))
  return json.loads(body)
 except Exception as e:
  log.append(dict(url=url,error=repr(e),elapsed=time.time()-t))
  raise
 finally:(out/'contacts.json').write_text(json.dumps(log,indent=2))
rows=[]
for x in plan:
 g,c,a,b=x['genome'],x['chrom'],x['start'],x['end'];tag=f'{g}_{c}_{a}_{b}';row=dict(**x,tag=tag)
 try:
  q=urllib.parse.urlencode(x);s=request('https://api.genome.ucsc.edu/getData/sequence?'+q,out/(tag+'_seq.json'))
  t=request('https://api.genome.ucsc.edu/getData/track?'+q+'&track=cpgIslandExt',out/(tag+'_track.json'))
  assert all((s[k],t[k])==(v,v) for k,v in x.items())
  dna=s['dna'].upper();assert len(dna)==b-a and not(set(dna)-set('ACGT'))
  assert isinstance(t['cpgIslandExt'],list) and len(t['cpgIslandExt'])==t.get('itemsReturned',0)
  fa=out/(tag+'.fa');fa.write_text('>'+tag+'\n'+dna+'\n')
  # Matched 100-kb input, cpgplot defaults. Explicit parameters.
  p=subprocess.run(['cpgplot','-sequence',str(fa),'-window','100','-minlen','200','-minoe','0.6','-minpc','50','-outfile',str(out/(tag+'_cpgplot.txt')),'-graph','none','-auto'],capture_output=True,text=True,timeout=90)
  (out/(tag+'_cpgplot.log')).write_text(p.stdout+p.stderr)
  row.update(status='ok',cpgplot_exit=p.returncode)
  p2=subprocess.run(['newcpgreport','-sequence',str(fa),'-window','200','-minlen','500','-minoe','0.65','-minpc','55','-outfile',str(out/(tag+'_newcpgreport.txt')),'-auto'],capture_output=True,text=True,timeout=90)
  (out/(tag+'_newcpgreport.log')).write_text(p2.stdout+p2.stderr)
  row['newcpgreport_exit']=p2.returncode
 except Exception as e:row.update(status='excluded_or_failed',error=repr(e))
 rows.append(row);(out/'dispositions.json').write_text(json.dumps(rows,indent=2));print(tag,row['status'],flush=True)
(out/'emboss_version.txt').write_text(subprocess.run(['cpgplot','-version'],capture_output=True,text=True).stdout+subprocess.run(['cpgplot','-version'],capture_output=True,text=True).stderr)
