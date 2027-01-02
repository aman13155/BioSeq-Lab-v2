"""V14 matched comparator rerun. Keep command log, raw GFF per enzyme, ORF FASTA, per-input results and timings."""
import json,random,sys,shutil,tempfile,time,subprocess,platform,re,statistics
from pathlib import Path
from validation import compare_tools as ct
from app import dna,pipeline
from Bio.Seq import Seq
from Bio import Restriction
root=Path('v14-emboss');root.mkdir(exist_ok=True)
seqs=json.loads(Path('validation/v13_native.json').read_text())
rng=random.Random(20270103)
for j in range(100):
 n=[150,300,600,1200,2500][j%5];gc=[.2,.35,.5,.65,.8][j//5%5];s=ct.rand_seq(n,gc,rng)
 if j%4==0:s='ATG'+s[:n-n%3]+'TAA'
 if j%4==1:s=str(Seq('ATG'+s[:n-n%3]+'TGA').reverse_complement())
 if j%4==2:s=ct.plant_sites(s,rng)
 seqs[f'syn{j:03}']=s
ct.write_fasta(root/'inputs.fa',seqs)
commands=[]; count=0; orig=ct.run
def run(cmd):
 global count
 t=time.perf_counter();r=orig(cmd);dt=time.perf_counter()-t
 commands.append({'command':cmd,'elapsed_s':dt})
 if cmd[0]=='fuzznuc':
  count+=1;shutil.copy(cmd[cmd.index('-outfile')+1],root/f'restriction_{count:02}.gff')
 return r
ct.run=run
with tempfile.TemporaryDirectory() as temp:
 p=Path(temp);o=ct.cmp_orfs(seqs,p,min_len=75);shutil.copy(p/'orf.fa',root/'emboss_orfs.fa')
 r=ct.cmp_restriction(seqs,p)
 # Recover full per-case reference data from preserved executable outputs.
 rows=[]
 for i,(name,enz) in enumerate(ct.ENZYMES.items(),1):
  ref={k:[] for k in seqs}
  for line in (root/f'restriction_{i:02}.gff').read_text().splitlines():
   if line.strip() and not line.startswith('#'):
    q=line.split('\t');ref[q[0]].append(int(q[3]))
  for k,s in seqs.items():
   a=next(x for x in dna._restriction(s) if x['enzyme']==name)
   expected=sorted(ref[k]);manual=[m.start()+1 for m in re.finditer('(?='+str(enz.site)+')',s)]
   rows.append(dict(seq=k,enzyme=name,emboss_starts=expected,manual_starts=manual,app_count=a['count'],app_starts=[x-enz.fst5 for x in a['positions']],agree=expected==manual and len(expected)==a['count'] and expected[:50]==[x-enz.fst5 for x in a['positions']]))
 # Timing of matched ORF task on same batches, includes CLI launch/output, not speed claim.
 timings=[]
 for n in (1,10,50):
  batch=dict(list(seqs.items())[:n]);f=p/'timing.fa';ct.write_fasta(f,batch)
  for rep in range(6):
   for label in (('app','emboss') if rep%2==0 else ('emboss','app')):
    t=time.perf_counter()
    if label=='app':
     for s in batch.values(): pipeline.find_orfs(s,75,limit=10**6)
    else: orig(['getorf','-sequence',str(f),'-outseq',str(p/'timing_orf.fa'),'-minsize','72','-find','3','-auto'])
    elapsed=time.perf_counter()-t
    timings.append(dict(n=n,rep=rep,tool=label,elapsed_s=elapsed,warmup=rep==0))
 (root/'restriction_cases.json').write_text(json.dumps(rows,indent=1))
 (root/'commands.json').write_text(json.dumps(commands,indent=2))
 (root/'timing.json').write_text(json.dumps(timings,indent=2))
 (root/'summary.json').write_text(json.dumps({'orf':o,'restriction':r,'per_case_n':len(rows),'per_case_agree':sum(x['agree'] for x in rows),'emboss_version':subprocess.check_output(['embossversion','-auto'],text=True).strip(),'python':platform.python_version(),'platform':platform.platform(),'timing_medians_s':{str(n):{k:statistics.median(x['elapsed_s'] for x in timings if x['n']==n and x['tool']==k and not x['warmup']) for k in ('app','emboss')} for n in (1,10,50)}},indent=2))
assert o['agree']==len(seqs) and r['agree']==r['n'] and all(x['agree'] for x in rows)
