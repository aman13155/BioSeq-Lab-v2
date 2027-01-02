"""V13 independent benchmark. No BLAST or folding submissions."""
import json,sys,random,time,urllib.request,urllib.parse,tarfile,io,gzip,re
from pathlib import Path
import numpy as np
from Bio.PDB import PDBParser,Superimposer
from Bio.Align import PairwiseAligner
from Bio.SeqUtils import seq1
from app.dna_extras import cpg_islands
out=Path("v13-results");out.mkdir(exist_ok=True)
def fetch(url,name):
    with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'BioSeqLab-validation/2.2.6','Accept':'application/json'}),timeout=25) as r:b=r.read()
    (out/name).write_bytes(b);return b
def dump(name,x):(out/name).write_text(json.dumps(x,indent=2))
def mask(n,ivs):
    a=np.zeros(n+1,dtype=np.int32)
    for s,e in ivs:
        s=max(0,s);e=min(n,e)
        if s<e:a[s]+=1;a[e]-=1
    return np.cumsum(a[:-1])>0
def genome(part):
    size=json.loads(fetch('https://api.genome.ucsc.edu/list/chromosomes?genome=hg19','chromosomes.json'))['chromosomes']
    rng=random.Random(20270103);regions=[]
    # Exclude all prior regions, including V12 planned intervals, from new cohort.
    prior=json.loads(Path('validation/v13_prior.json').read_text())
    for i in range(1,23):
        c=f'chr{i}'
        for j in range(10):
            while True:
                a=rng.randrange(int(size[c])-100000+1);b=a+100000
                if not any(c==d and a<e and b>s for d,s,e in prior+regions):break
            regions.append([c,a,b])
    dump('planned_all.json',regions)
    raw=fetch('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE43nnn/GSE43512/suppl/GSE43512_RAW.tar','GSE43512_RAW.tar')
    refs={}
    with tarfile.open(fileobj=io.BytesIO(raw)) as tar:
        for m in tar.getmembers():
            if any(s in m.name for s in ['GSM1064675','GSM1064676']) and m.name.endswith('.bed.gz'):
                b=tar.extractfile(m).read();name=Path(m.name).name;(out/name).write_bytes(b)
                refs[name]=[(x[0],int(x[1]),int(x[2])) for l in gzip.decompress(b).decode().splitlines() if (x:=l.split()) and x[0].startswith('chr') and len(x)>=3 and x[1].isdigit()]
    assert len(refs)==2
    rows=[]
    for c,a,b in regions[part::4]:
        tag=f'{c}_{a}_{b}';row={'region':tag}
        try:
            q=f'genome=hg19;chrom={c};start={a};end={b}'
            seq=json.loads(fetch('https://api.genome.ucsc.edu/getData/sequence?'+q,tag+'_seq.json'))['dna'].upper();time.sleep(.4)
            if len(seq)!=100000 or set(seq)-set('ACGT'):row.update(status='excluded',canonical_bp=sum(x in 'ACGT' for x in seq));continue
            rawtrack=json.loads(fetch('https://api.genome.ucsc.edu/getData/track?track=cpgIslandExt;'+q,tag+'_track.json'));time.sleep(.4)
            track=rawtrack['cpgIslandExt'];assert isinstance(track,list) and rawtrack.get('genome')=='hg19' and rawtrack.get('chrom')==c and rawtrack.get('start')==a and rawtrack.get('end')==b;assert rawtrack.get('itemsReturned',0)==len(track)
            pred=[]
            for x in (0,50000):
                y=x+50000;l=max(0,x-2000);h=min(100000,y+2000)
                pred.extend((max(x,l+z['start']-1),min(y,l+z['end'])) for z in cpg_islands(seq[l:h])['islands'])
            p=mask(len(seq),pred);row.update(status='ok',predicted_bp=int(p.sum()),predicted_intervals=pred,metrics={})
            for k,ivals in {'UCSC':[(c,int(t['chromStart']),int(t['chromEnd'])) for t in track],**refs}.items():
                t=mask(len(seq),[(s-a,e-a) for ch,s,e in ivals if ch==c and s<b and e>a])
                row['metrics'][k]=dict(zip(['tn','fn','fp','tp'],map(int,np.bincount(p.astype(int)*2+t.astype(int),minlength=4))))
        except Exception as ex: row.update(status='error',error=repr(ex))
        finally:rows.append(row);dump('holdout.json',rows)
def structure():
    from app.databases import alphafold_pdb_text
    accs='P04637 P00533 P38398 P69905 P68871 P01308 P02144 P00734 P00918 P04040 P00441 P00338 P02768 P01112 P01116 P01111 P04626 P35222 P31749 P24941 P06493 P37840 P0CG47 P61626 P02787 P02769 P00450 P08238 P07900 P11142'.split()
    # Fixed list, select only first high-coverage X-ray chain listed by UniProt, retain all exclusions.
    parser=PDBParser(QUIET=True);align=PairwiseAligner();align.match_score=2;align.mismatch_score=-4;align.open_gap_score=-8;align.extend_gap_score=-1
    rows=[]
    def ca(ch):
        r=[x for x in ch if x.id[0]==' ' and 'CA' in x];return ''.join(seq1(x.resname) for x in r),r
    for acc in accs:
        row={'accession':acc}
        try:
            u=json.loads(fetch(f'https://rest.uniprot.org/uniprotkb/{acc}.json',acc+'.json'));n=u['sequence']['length']
            candidates=[]
            for x in u.get('uniProtKBCrossReferences',[]):
                if x['database']!='PDB':continue
                p={y['key']:y['value'] for y in x.get('properties',[])}
                if p.get('Method')!='X-ray':continue
                for g in p.get('Chains','').split(', '):
                    m=re.fullmatch(r'([A-Za-z0-9/]+)=(\d+)-(\d+)',g.strip())
                    if m and (int(m[3])-int(m[2])+1)/n>=.8:
                        candidates.append((float(p.get('Resolution','99 A').split()[0]),x['id'],m[1].split('/')[0]))
            if not candidates:raise ValueError('no >=80% mapped X-ray chain')
            res,pdb,chain=sorted(candidates)[0];row.update(pdb=pdb,chain=chain,resolution=res)
            (out/(acc+'.pdb')).write_text(alphafold_pdb_text(acc))
            fetch(f'https://files.rcsb.org/download/{pdb}.pdb',pdb+'.pdb')
            model=parser.get_structure(acc,out/(acc+'.pdb'))[0]['A']; ref=parser.get_structure(pdb,out/(pdb+'.pdb'))[0][chain]
            a,ar=ca(model);b,br=ca(ref);al=align.align(a,b)[0]
            pairs=[(i,j) for (s,e),(t,f) in zip(*al.aligned) for i,j in zip(range(s,e),range(t,f)) if a[i]==b[j]]
            if len(pairs)<.8*len(a) or len(pairs)<.8*len(b):raise ValueError('actual identity coverage <80%')
            sup=Superimposer();sup.set_atoms([br[j]['CA'] for i,j in pairs],[ar[i]['CA'] for i,j in pairs])
            row.update(status='ok',model_ca=len(a),ref_ca=len(b),matched_ca=len(pairs),rmsd=float(sup.rms),pairs=pairs)
        except Exception as e:row.update(status='excluded_or_error',reason=repr(e))
        rows.append(row);dump('structures.json',rows);time.sleep(.5)
        if sum(r['status']=='ok' for r in rows)>=20:break
def genes():
    from app.databases import ncbi_gene_from_symbol,uniprot
    symbols='BRCA1 EGFR TP53 KRAS NRAS HRAS BRAF PTEN AKT1 MYC APC RB1 CDKN2A ERBB2 ESR1 HIF1A VEGFA SOD1 APP MAPT'.split()
    rows=[]
    for sym in symbols:
        row={'symbol':sym}
        try:
            ref=json.loads(fetch('https://rest.genenames.org/fetch/symbol/'+sym,sym+'_hgnc.json'))['response']['docs'][0]
            n=ncbi_gene_from_symbol(sym,'9606');u=uniprot(sym,'9606')
            row.update(status='ok',ncbi=n,uniprot=u,checks={'gene_id':str(ref.get('entrez_id'))==n['gene_id'],'gene_symbol':ref['symbol']==n['symbol'],'taxonomy':n['taxid']=='9606','uniprot_accession':u['accession'] in ref.get('uniprot_ids',[]),'uniprot_gene':u['gene']==ref['symbol'],'uniprot_organism':u['organism']=='Homo sapiens'})
        except Exception as e:row.update(status='error',error=repr(e))
        rows.append(row);dump('genes.json',rows);time.sleep(1)
if __name__=='__main__':
    if sys.argv[1]=='genome':genome(int(sys.argv[2]))
    else:{'structure':structure,'genes':genes}[sys.argv[1]]()
