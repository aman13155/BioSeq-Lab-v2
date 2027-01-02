"""Expanded EMBOSS cross-check on 100 genomic windows and 100 seeded synthetic inputs."""
import json,random,sys,shutil,tempfile
from pathlib import Path
from validation import compare_tools as ct
from app import dna,pipeline
from Bio.Seq import Seq
root=Path('v13-comparison');root.mkdir(exist_ok=True)
seqs=json.loads(Path('validation/v13_native.json').read_text())
rng=random.Random(20270103)
for j in range(100):
    n=[150,300,600,1200,2500][j%5];gc=[.2,.35,.5,.65,.8][j//5%5]
    s=ct.rand_seq(n,gc,rng)
    if j%4==0:s='ATG'+s[:n-n%3]+'TAA'
    if j%4==1:s=str(Seq('ATG'+s[:n-n%3]+'TGA').reverse_complement())
    if j%4==2:s=ct.plant_sites(s,rng)
    seqs[f'syn{j:03}']=s
ct.write_fasta(root/'inputs.fa',seqs)
with tempfile.TemporaryDirectory() as temp:
    p=Path(temp);o=ct.cmp_orfs(seqs,p,min_len=75)
    shutil.copy(p/'orf.fa',root/'emboss_orfs.fa')
    r=ct.cmp_restriction(seqs,p)
    shutil.copy(p/'all.fa',root/'emboss_inputs.fa')
    # Existing comparator tests exported positions; retain a separate direct count and capped coordinate check.
    import re
    from Bio import Restriction
    manual=[]
    for k,s in seqs.items():
        for row in dna._restriction(s):
            e=getattr(Restriction,row['enzyme']);site=str(e.site)
            xs=[m.start()+int(e.fst5)+1 for m in re.finditer('(?='+site+')',s)]
            manual.append(dict(seq=k,enzyme=row['enzyme'],expected_count=len(xs),actual_count=row['count'],position_match=xs[:50]==row['positions']))
    (root/'manual_motifs.json').write_text(json.dumps(manual))
    (root/'results.json').write_text(json.dumps({'orf':o,'restriction':r,'manual_n':len(manual),'manual_agree':sum(x['expected_count']==x['actual_count'] and x['position_match'] for x in manual)},indent=2))
print((root/'results.json').read_text())
assert o['agree']==len(seqs) and r['agree']==r['n'] and all(x['expected_count']==x['actual_count'] and x['position_match'] for x in manual)
