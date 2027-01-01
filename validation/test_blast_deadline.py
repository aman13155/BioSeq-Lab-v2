from unittest.mock import patch
from app import pipeline
import json
rows=[]
with patch.object(pipeline,'_blast_request',return_value='RID = TEST_RID\nRTOE = 5136\n') as network,patch.object(pipeline.time,'sleep') as sleep:
    try: pipeline.blast_search('MKTLLAGVGGNV','Protein',max_wait=900)
    except TimeoutError as e:
        assert '5136s' in str(e) and 'TEST_RID' in str(e)
        assert network.call_count==1 and sleep.call_count==0
        rows.append({'case':'ETA exceeds budget','pass':True,'network_calls':network.call_count,'sleep_calls':sleep.call_count,'message':str(e)})
    else: raise AssertionError('Expected bounded timeout')
# The upstream first estimate is respected, and a no-hit terminal reply remains supported.
with patch.object(pipeline,'_blast_request',side_effect=['RID = TEST_RID\nRTOE = 10\n','Status=READY\nThereAreHits=no']) as network,patch.object(pipeline.time,'sleep') as sleep:
    assert pipeline.blast_search('ATGCGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT','DNA')==[]
    assert network.call_count==2 and sleep.call_args.args[0]==60
    rows.append({'case':'no hits after compliant initial wait','pass':True,'network_calls':network.call_count,'initial_sleep_s':sleep.call_args.args[0]})
print(json.dumps(rows,indent=2))
