"""Independent holdout and experimental structure comparison; no BLAST or folding requests."""
import json,sys,urllib.request,random,time,tarfile,io,gzip
from pathlib import Path
import numpy as np
from Bio.PDB import PDBParser, Superimposer
from Bio.Align import PairwiseAligner
from Bio.SeqUtils import seq1
from app.dna_extras import cpg_islands
out=Path('v12-evidence');out.mkdir(exist_ok=True)
def fetch(url,name):
    req=urllib.request.Request(url,headers={'User-Agent':'BioSeqLab-validation/2.2.5'})
    with urllib.request.urlopen(req,timeout=30) as r: b=r.read()
    (out/name).write_bytes(b);return b
def dump(name,x): (out/name).write_text(json.dumps(x,indent=2))
def metrics(p,t):
    tp=int((p&t).sum());fp=int((p&~t).sum());fn=int((~p&t).sum());tn=int((~p&~t).sum())
    return dict(tp=tp,fp=fp,fn=fn,tn=tn,precision=tp/(tp+fp) if tp+fp else None,recall=tp/(tp+fn) if tp+fn else None,f1=2*tp/(2*tp+fp+fn) if 2*tp+fp+fn else None)
def genome():
    # Select exactly one 100-kb window per autosome before inspecting sequence or predictions.
    sizes=json.loads(fetch('https://api.genome.ucsc.edu/list/chromosomes?genome=hg19','chromosomes.json'))['chromosomes']
    rng=random.Random(20270102); regions=[]
    prior={'chr1':(10000000,11000000),'chr19':(5000000,6000000),'chr2':(10000000,10250000),'chr7':(5000000,5250000),'chr11':(10000000,10250000),'chr22':(20000000,20250000)}
    for i in range(1,23):
        c=f'chr{i}';n=int(sizes[c]);a=rng.randrange(n-100000+1);b=a+100000
        # Reject proposed window overlapping original region before any reference query.
        while c in prior and a<prior[c][1] and b>prior[c][0]:
            a=rng.randrange(n-100000+1);b=a+100000
        regions.append([c,a,b])
    dump('planned_regions.json',regions)
    raw=fetch('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE43nnn/GSE43512/suppl/GSE43512_RAW.tar','GSE43512_RAW.tar')
    beds={}
    with tarfile.open(fileobj=io.BytesIO(raw)) as tar:
        for m in tar.getmembers():
            if ('GSM1064675' in m.name or 'GSM1064676' in m.name) and m.name.endswith('.bed.gz'):
                b=tar.extractfile(m).read();name=Path(m.name).name;(out/name).write_bytes(b)
                beds[name]=[(x[0],int(x[1]),int(x[2])) for l in gzip.decompress(b).decode().splitlines() if (x:=l.split()) and x[0].startswith('chr') and len(x)>=3 and x[1].isdigit()]
    assert len(beds)==2
    rows=[]
    for c,a,b in regions:
        tag=f'{c}_{a}_{b}';row={'region':tag,'planned_bp':b-a}
        try:
            q=f'genome=hg19;chrom={c};start={a};end={b}'
            seq=json.loads(fetch('https://api.genome.ucsc.edu/getData/sequence?'+q,tag+'_seq.json'))['dna'].upper()
            time.sleep(0.4)
            if len(seq)!=b-a or set(seq)-set('ACGT'):
                row.update(status='excluded',reason='noncanonical or wrong-length DNA',canonical_bp=sum(x in 'ACGT' for x in seq));continue
            rawtrack=json.loads(fetch('https://api.genome.ucsc.edu/getData/track?track=cpgIslandExt;'+q,tag+'_track.json'))
            track=rawtrack.get('cpgIslandExt',[]);assert rawtrack.get('itemsReturned',len(track))==len(track)
            p=np.zeros(len(seq),bool)
            for x in range(0,len(seq),50000):
                y=min(len(seq),x+50000);l=max(0,x-2000);h=min(len(seq),y+2000)
                for z in cpg_islands(seq[l:h])['islands']:
                    s=max(x,l+z['start']-1);e=min(y,l+z['end'])
                    if s<e:p[s:e]=1
            refs={'UCSC':[(c,int(x['chromStart']),int(x['chromEnd'])) for x in track],**beds}
            counts={}
            for k,ivals in refs.items():
                t=np.zeros(len(p),bool)
                for ch,s,e in ivals:
                    if ch==c and s<b and e>a:t[max(0,s-a):min(len(t),e-a)]=True
                counts[k]=metrics(p,t)
            row.update(status='ok',predicted_bp=int(p.sum()),metrics=counts)
        except Exception as e:row.update(status='error',error=repr(e))
        finally:
            rows.append(row);dump('holdout_results.json',rows);time.sleep(0.4)
    print(json.dumps(rows))
def structure():
    parser=PDBParser(QUIET=True)
    models={}
    for acc in ('P69905','P68871'):
        # API adapter from version 2.2.5 returns AlphaFold DB model, not a new prediction.
        from app.databases import alphafold_pdb_text
        pdb=alphafold_pdb_text(acc);(out/(acc+'.pdb')).write_text(pdb)
        models[acc]=parser.get_structure(acc,out/(acc+'.pdb'))[0]['A']
    refs={}
    for pdb in ('2HHB','1HHO'):
        fetch(f'https://files.rcsb.org/download/{pdb}.pdb',pdb+'.pdb')
        refs[pdb]=parser.get_structure(pdb,out/(pdb+'.pdb'))
        assert 'x-ray' in refs[pdb].header['structure_method'].lower()
    def ca(chain):
        residues=[r for r in chain if r.id[0]==' ' and 'CA' in r]
        return ''.join(seq1(r.resname) for r in residues),residues
    rows=[]
    a=PairwiseAligner();a.mode='global';a.match_score=2;a.mismatch_score=-4;a.open_gap_score=-8;a.extend_gap_score=-1
    for acc,chain in models.items():
        m,mr=ca(chain)
        for pdb,s in refs.items():
            ch='A' if acc=='P69905' else 'B'
            t,tr=ca(s[0][ch]);al=a.align(m,t)[0];pairs=[]
            for (ms,me),(ts,te) in zip(*al.aligned):
                for i,j in zip(range(ms,me),range(ts,te)):
                    if m[i]==t[j]:pairs.append((i,j))
            assert len(pairs)/len(t)>.95 and len(pairs)/len(m)>.95
            fixed=[tr[j]['CA'] for i,j in pairs];moving=[mr[i]['CA'] for i,j in pairs]
            sup=Superimposer();sup.set_atoms(fixed,moving)
            rot,trans=sup.rotran;d=np.linalg.norm(np.array([x.coord for x in moving])@rot+trans-np.array([x.coord for x in fixed]),axis=1)
            row=dict(accession=acc,pdb=pdb,chain=ch,resolution=s.header['resolution'],model_ca=len(m),experimental_ca=len(t),matched_ca=len(pairs),rmsd_angstrom=float(sup.rms),median_distance_angstrom=float(np.median(d)),fraction_within_2A=float(np.mean(d<=2.0)),pair_indices=pairs)
            rows.append(row);dump('structure_comparison.json',rows)
    print(json.dumps(rows))
if __name__=='__main__':{'genome':genome,'structure':structure}[sys.argv[1]]()
