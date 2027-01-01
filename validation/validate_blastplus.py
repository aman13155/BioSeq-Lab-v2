from pathlib import Path
from Bio import SeqIO
from app.pipeline import parse_blast_xml, blast_search
from unittest.mock import patch
import subprocess, json, xml.etree.ElementTree as ET, math, sys
root=Path(__file__).resolve().parent/'blast'
out=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path('blast-evidence').resolve()
out.mkdir(parents=True,exist_ok=True)
rows=[]
def run(*args):
    return subprocess.run(args,check=True,capture_output=True,text=True).stdout
versions={x:run(x,'-version') for x in ('blastn','blastp','makeblastdb')}
for kind,program,dbtype in [('dna','blastn','nucl'),('protein','blastp','prot')]:
    fa=root/f'{kind}.fa';db=out/f'{kind}_db'
    run('makeblastdb','-in',str(fa),'-dbtype',dbtype,'-parse_seqids','-out',str(db))
    for rec in SeqIO.parse(fa,'fasta'):
        q=out/f'{kind}_{rec.id}.fa';SeqIO.write(rec,q,'fasta')
        xml=out/f'{kind}_{rec.id}.xml'
        run(program,'-query',str(q),'-db',str(db),'-evalue','0.001','-max_target_seqs','10','-outfmt','5','-out',str(xml))
        raw=xml.read_text();hits=parse_blast_xml(raw,len(rec.seq))
        doc=ET.fromstring(raw);x=doc.find('.//Hit');h=x.find('.//Hsp')
        length=int(h.findtext('Hsp_align-len')); qspan=abs(int(h.findtext('Hsp_query-to'))-int(h.findtext('Hsp_query-from')))+1
        expected={'accession':x.findtext('Hit_accession'),'identity':100*int(h.findtext('Hsp_identity'))/length,'query_coverage':100*qspan/len(rec.seq),'alignment_length':length,'e_value':float(h.findtext('Hsp_evalue')),'bit_score':float(h.findtext('Hsp_bit-score'))}
        top=hits[0];checks={k: (math.isclose(top[k],v,rel_tol=1e-9) if isinstance(v,(int,float)) else top[k]==v) for k,v in expected.items()}
        checks['exact_self_hit']=(rec.id==top['accession'] or (rec.id.rsplit('.',1)[0]==top['accession'] and rec.id in (x.findtext('Hit_id','')+'|'+x.findtext('Hit_def','')).replace(' ','|').split('|'))) and top['identity']==100 and top['query_coverage']==100
        assert all(checks.values()),(kind,rec.id,top,checks)
        # Full application submit/poll/retrieve with actual XML, not a live HTTP test.
        with patch('app.pipeline._blast_request',side_effect=['RID = FIXTURE012\nRTOE = 10\n','Status=READY\nThereAreHits=yes',raw]) as net,patch('app.pipeline.time.sleep') as sleep:
            returned=blast_search(str(rec.seq),'DNA' if kind=='dna' else 'Protein')
            assert returned==hits and net.call_count==3 and sleep.call_args.args[0]==60
        rows.append({'kind':kind,'query':rec.id,'length':len(rec.seq),'checks':checks,'top_hit':top,'result_count':len(hits),'controlled_transport_pass':True})
        print(kind,rec.id,'PASS',flush=True)
# reject a wrong query length
try:parse_blast_xml(raw,len(rec.seq)+1)
except ValueError:pass
else:raise AssertionError('wrong query length accepted')
(out/'results.json').write_text(json.dumps({'versions':versions,'rows':rows,'wrong_query_length_rejected':True},indent=2))
assert len(rows)==16
