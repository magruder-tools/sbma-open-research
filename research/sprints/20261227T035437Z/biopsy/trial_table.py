"""Summarize locally saved ClinicalTrials.gov API v2 single-study JSON.
Uses only registry-level metadata. Retrieval date and byte digests can change.
Usage: python3 trial_table.py folder_with_NCTxxxx.json [output_csv]
"""
from pathlib import Path
import json,hashlib,sys,csv
IDS='NCT00851461 NCT01984957 NCT02124057 NCT02156141 NCT04944940 NCT05107349 NCT05517603 NCT06169046 NCT06411912 NCT07968662'.split()

def run(folder,file):
    rows=[]
    for uid in IDS:
        b=(folder/(uid+'.json')).read_bytes()
        r=json.loads(b)
        p=r['protocolSection']
        id=p['identificationModule']
        assert id['nctId']==uid
        s=p['statusModule']
        d=p['designModule']
        n=d['enrollmentInfo']
        o=p['outcomesModule']
        out=dict(id=uid,study=id['briefTitle'],type=d['studyType'],status=s['overallStatus'],
                 date_posted=s['lastUpdatePostDateStruct']['date'],enrollment=n['count'],basis=n['type'],
                 has_results=r['hasResults'],primary_outcomes=len(o['primaryOutcomes']),
                 primary_time=' | '.join(x['timeFrame'] for x in o['primaryOutcomes']),
                 url='https://clinicaltrials.gov/study/'+uid,sha256=hashlib.sha256(b).hexdigest())
        rows.append(out)
    with file.open('w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
if __name__=='__main__':
    if not __debug__:raise ValueError('Do not disable assertions')
    run(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).with_name('results')/'trials.csv')
