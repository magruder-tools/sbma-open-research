"""Audit specific public outcome fields, keeping registry contacts out of the output.
The short findings are from the dated snapshots. Requery with --live to detect changes.
"""
from tables import *
import html,json

def norm(v):
    s=v.decode('utf8')
    s=re.sub('<(?:style|script).*?</(?:style|script)>',' ',s,flags=re.S|re.I)
    return ' '.join(html.unescape(re.sub('<[^>]+>',' ',s)).split())
def registry(cache,out,live=False):
    rows=[];v={}
    with (HERE/'sources.tsv').open() as f:
        info=[r for r in csv.DictReader(f,delimiter='\t') if r['file'].endswith(('.html','.json'))]
    for item in info:
        name=item['file']
        if live:
            with urllib.request.urlopen(item['url'],timeout=40) as f:raw=f.read(2**22)
        else:raw=source(cache,name)
        v[name]=raw
        print(name,'matches snapshot',hashlib.sha256(raw).hexdigest()==item['sha256'])
    u=norm(v['UMIN000026150-en.html'])
    outcome=u.split('Key secondary outcomes',1)[1].split('Study type',1)[0]
    text=u.split('Results date posted')[0].split('Publication of results')[-1]
    assert '反復刺激法による複合筋活動電位の減衰率' in outcome
    assert '室温下、寒冷時の末梢神経伝導検査' in outcome and 'Harvey-Masland test' in outcome
    assert 'Harvey-Masland' not in text and '反復刺激' not in text
    for label in ['UMIN000026150','jRCTs041180106','jRCT2041240174']:
        page=norm(v[label+'-ministry-en.html'])
        assert label in page
        sec=page.split('Secondary Outcome',1)[1].split('Key inclusion',1)[0]
        prim=page.split('Primary Outcome',1)[1].split('Secondary Outcome',1)[0]
        isold=label!='jRCT2041240174'
        assert ('Harvey-Masland test' in sec)==isold and ('ten seconds test' in sec)==isold
        assert ('distal latencies' in prim)==isold and ('ALSFRS-R' in prim)!=isold
        if label=='jRCTs041180106':assert 'UMIN000026150' in page
        if not isold:assert 'NCT06862596' in page and 'Grip strength' in sec and 'Tongue pressure' in sec
        rows.append(dict(record=label,trial='MEXPRESS' if isold else 'CAMCR-026',
                primary='latency difference' if isold else 'ALSFRS-R',lists_10s='ten seconds test' in sec,
                lists_Harvey_Masland='Harvey-Masland' in sec,lists_tongue='tongue pressure' in sec.lower()))
    obj=json.loads(v['NCT06862596.json']);r=obj['protocolSection']
    assert r['identificationModule']['secondaryIdInfos'][0]['id']=='jRCT2041240174'
    design=r['designModule']
    entry=r['outcomesModule']['primaryOutcomes']
    assert len(entry)==1 and 'ALSFRS-R' in entry[0]['measure'] and '4weeks' in entry[0]['timeFrame']
    assert design['designInfo']['interventionModel']=='PARALLEL' and design['enrollmentInfo']['count']==68
    assert not obj['hasResults'] and r['statusModule']['overallStatus']=='ACTIVE_NOT_RECRUITING'
    assert r['statusModule']['lastUpdatePostDateStruct']['date']=='2026-11-17'
    sec=' '.join(z['measure'].lower() for z in r['outcomesModule']['secondaryOutcomes'])
    assert 'grip strength' in sec and 'release' not in sec and 'repetitive' not in sec
    assert '≥ 24 and ≤ 42' in r['eligibilityModule']['eligibilityCriteria']
    rows.append(dict(record='NCT06862596',trial='CAMCR-026',primary='ALSFRS-R',lists_10s=False,
                     lists_Harvey_Masland=False,lists_tongue='tongue pressure' in sec))
    save(out,'registries',rows)
if __name__=='__main__':
    live='--live' in sys.argv
    if live:sys.argv.remove('--live')
    registry(*inputs(),live=live)
