"""Fixed-region genomic and independent integration audit; no BLAST submissions."""
import json, sys, subprocess, time, re, gzip, tarfile, io, urllib.request
from pathlib import Path
import numpy as np
from Bio.SeqUtils import seq1
from app.dna_extras import cpg_islands
from app import databases
from validation.compare_tools import parse_cpg
out=Path('v9-external');out.mkdir(exist_ok=True)
def dump(name,obj):
 (out/name).write_text(json.dumps(obj,indent=2,default=str))
def fetch(url,name,body=None):
 req=urllib.request.Request(url,data=body,headers={'User-Agent':'BioSeqLab-validation/2.2.4','Content-Type':'text/plain'} if body else {'User-Agent':'BioSeqLab-validation/2.2.4'})
 with urllib.request.urlopen(req,timeout=40) as r: data=r.read()
 (out/name).write_bytes(data);return data
def metric(p,t):
 tp=int((p&t).sum());fp=int((p&~t).sum());fn=int((~p&t).sum());tn=int((~p&~t).sum())
 return dict(tp=tp,fp=fp,fn=fn,tn=tn,precision=tp/(tp+fp) if tp+fp else None,recall=tp/(tp+fn) if tp+fn else None,F1=2*tp/(2*tp+fp+fn) if 2*tp+fp+fn else None,IoU=tp/(tp+fp+fn) if tp+fp+fn else None)
def genome():
 regions=[('chr1',10000000,11000000),('chr19',5000000,6000000),('chr2',10000000,10250000),('chr7',5000000,5250000),('chr11',10000000,10250000),('chr22',20000000,20250000)]
 beds={};errors=[]
 try:
  raw=fetch('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE43nnn/GSE43512/suppl/GSE43512_RAW.tar','GSE43512_RAW.tar')
  with tarfile.open(fileobj=io.BytesIO(raw)) as tar:
   for m in tar.getmembers():
    if 'GSM1064675' in m.name or 'GSM1064676' in m.name:
     if not m.name.endswith('.bed.gz'):continue
     b=tar.extractfile(m).read();name=Path(m.name).name;(out/name).write_bytes(b)
     beds[name]=[(x[0],int(x[1]),int(x[2])) for line in gzip.decompress(b).decode().splitlines() if (x:=line.split()) and x[0].startswith('chr') and len(x)>=3 and x[1].isdigit()]
 except Exception as e:errors.append(['BioCAP',repr(e)])
 rows=[]
 for c,a,b in regions:
  try:
   tag=f'{c}_{a}_{b}';params=f'genome=hg19;chrom={c};start={a};end={b}'
   seq=json.loads(fetch('https://api.genome.ucsc.edu/getData/sequence?'+params,tag+'_seq.json'))['dna'].upper()
   track=json.loads(fetch('https://api.genome.ucsc.edu/getData/track?track=cpgIslandExt;'+params,tag+'_track.json'))['cpgIslandExt']
   assert len(seq)==b-a and set(seq)<=set('ACGT'), 'region contains ambiguity or unexpected length'
   n=len(seq);pred=np.zeros(n,bool);emb=pred.copy();tiles={};inds={}
   for x in range(0,n,50000):
    y=min(n,x+50000);l=max(0,x-2000);h=min(n,y+2000);k=f'tile{x}';tiles[k]=seq[l:h];inds[k]=(x,y,l)
    for hit in cpg_islands(tiles[k])['islands']:
     s=max(l+hit['start']-1,x);e=min(l+hit['end'],y)
     if s<e:pred[s:e]=1
   fasta=out/(tag+'.fa');fasta.write_text(''.join('>'+k+'\n'+v+'\n' for k,v in tiles.items()))
   report=out/(tag+'_emboss.txt');subprocess.run(['newcpgreport','-sequence',str(fasta),'-outfile',str(report),'-window','200','-minlen','500','-minpc','55','-minoe','0.65','-auto'],check=True,capture_output=True)
   parsed=parse_cpg(report)
   assert set(parsed)==set(tiles), 'incomplete EMBOSS report'
   for k, intervals in parsed.items():
    x,y,l=inds[k]
    for s,e in intervals:
     s=max(l+s-1,x);e=min(l+e,y)
     if s<e:emb[s:e]=1
   targets={'EMBOSS':emb}
   for name,intervals in {'UCSC':[(c,int(i['chromStart']),int(i['chromEnd'])) for i in track],**beds}.items():
    t=np.zeros(n,bool)
    for ch,s,e in intervals:
     if ch==c and s<b and e>a:t[max(0,s-a):min(n,e-a)]=1
    targets[name]=t
   rows.append(dict(region=tag,bases=n,predicted_bp=int(pred.sum()),metrics={k:metric(pred,v) for k,v in targets.items()}))
  except Exception as e:errors.append([c,repr(e)])
  dump('genome_results.json',dict(rows=rows,errors=errors));print(json.dumps(dict(rows=rows,errors=errors)),flush=True)
def remote():
 rows=[]
 for symbol,gene,acc in [('BRCA1','672','P38398'),('EGFR','1956','P00533')]:
  try:
   raw=databases.run_lookup(symbol=symbol,taxid='9606');dump(symbol+'_lookup.json',raw)
   s=raw['sources'];rows.append(dict(symbol=symbol,expected_gene=gene,expected_accession=acc,gene_match=str(s['ncbi_gene'].get('data',{}).get('gene_id'))==gene,uniprot_match=raw['query'].get('uniprot')==acc,status={k:v['status'] for k,v in s.items()}))
  except Exception as e:rows.append(dict(symbol=symbol,error=repr(e)))
 dump('database_results.json',rows);print(json.dumps(rows),flush=True)
 def ca(pdb):
  return ''.join(seq1(l[17:20]) for l in pdb.splitlines() if l.startswith('ATOM') and l[12:16].strip()=='CA' and l[21]=='A' and l[16] in ' A')
 rows=[];fragment=None
 for acc in ['P69905','P68871']:
  try:
   fa=fetch(f'https://rest.uniprot.org/uniprotkb/{acc}.fasta',acc+'.fasta').decode();ref=''.join(fa.splitlines()[1:])
   pdb=databases.alphafold_pdb_text(acc);(out/(acc+'.pdb')).write_text(pdb)
   q=ca(pdb);rows.append(dict(accession=acc,reference=len(ref),ca=len(q),exact=q==ref));fragment=ref[:35] if fragment is None else fragment
  except Exception as e:rows.append(dict(accession=acc,error=repr(e)))
 if fragment:
  try:
   pdb=fetch('https://api.esmatlas.com/foldSequence/v1/pdb/','esmfold.pdb',fragment.encode()).decode();q=ca(pdb);rows.append(dict(service='ESMFold',query=fragment,ca=len(q),exact=q==fragment))
  except Exception as e:rows.append(dict(service='ESMFold',error=repr(e)))
 else:rows.append(dict(service='ESMFold',status='not attempted: no validated input retrieval'))
 dump('structure_results.json',rows);print(json.dumps(rows),flush=True)
if __name__=='__main__':
 {'genome':genome,'remote':remote}[sys.argv[1]]()
