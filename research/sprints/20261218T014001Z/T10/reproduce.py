"""Safety endpoints from public aggregates. Run --online to check both public sources."""
import argparse,csv,json,subprocess
from pathlib import Path
from urllib.request import urlopen
from math import sqrt
from scipy.stats import fisher_exact
P=Path(__file__).resolve().parent
REG='https://clinicaltrials.gov/api/v2/studies/NCT06411912'
EU=('https://euclinicaltrials.eu/ctis-public-api/documents/2023-507128-22-00/'
    '3b0a2ccf-1e06-4f07-a14b-5220e08fee64/download')
def get(url):
    with urlopen(url,timeout=60) as f:
        return f.read()

def verify(reg,pdf,rows):
    results=json.loads(reg)['resultsSection']
    ae=results['adverseEventsModule']
    outcomes=results['outcomeMeasuresModule']['outcomeMeasures']
    assert len(outcomes)==14 and str(ae['frequencyThreshold'])=='0'
    assert [len(ae[k]) for k in ('seriousEvents','otherEvents')]==[6,119]
    names=[r['term'].casefold() for k in ('otherEvents','seriousEvents') for r in ae[k]]
    assert not any('fall' in t for t in names)
    assert not any('fall' in r['title'].casefold() for r in outcomes)
    assert len(set(names))==124
    for row in rows:
        group=next(g for g in ae['eventGroups'] if g['title']==row['arm'])
        assert group['seriousNumAtRisk']==group['otherNumAtRisk']==row['n']
        for category in ('serious','other'):
            terms=ae[category+'Events']
            counted=sum(next(s['numAffected'] for s in k['stats'] if s['groupId']==group['id']) for k in terms)
            assert counted==row[category+'_terms_affected_sum']
        for nr,keys in [(2,['any','related','serious','serious_related']),
                        (14,['grade1_row','grade2_row','grade3_row'])]:
            outcome=outcomes[nr-1]
            gid=next(g['id'] for g in outcome['groups'] if g['title']==row['arm'])
            assert int(next(g['value'] for g in outcome['denoms'][0]['counts'] if g['groupId']==gid))==row['n']
            assert len(outcome['classes'])==len(keys)
            for i,(key,c) in enumerate(zip(keys,outcome['classes']),1):
                values=c['categories'][0]
                if nr==14:
                    assert 'Grade '+str(i) in c['title']
                    assert values['title']=='Any Grade 3 or Above TEAEs'
                assert int(next(g['value'] for g in values['measurements'] if g['groupId']==gid))==row[key]
    raw=subprocess.run(['pdftotext','-layout','-','-'],input=pdf,capture_output=True,check=True).stdout.decode()
    pages=[' '.join(page.split()) for page in raw.split('\f')]
    assert len(pages)>=12
    assert '35.7% versus 7.7%' in pages[8] and 'Grade 4 or Grade 5' in pages[8]
    assert '3 (10.7%)' in pages[8] and '3 (11.5%)' in pages[8]
    assert 'the AE with the highest grade' in pages[5]
    print('Checked results table units, counts and labels, and CTIS pp. 6 and 9.')

def wilson(x,n):
    p=x/n
    z=1.959963984540054
    center=(p+z*z/(2*n))/(1+z*z/n)
    half=z/(1+z*z/n)*sqrt(p*(1-p)/n+z*z/(4*n*n))
    return center-half,center+half

def contrast(x,n,y,m):
    p,q=x/n,y/m
    l,h=wilson(x,n)
    lf,hf=wilson(y,m)
    d=p-q
    return (x,n,y,m,p,q,d,d-sqrt((p-l)**2+(hf-q)**2),
            d+sqrt((h-p)**2+(q-lf)**2),float(fisher_exact([[x,n-x],[y,m-y]])[1]))

def save(name,headers,items):
    with (P/name).open('w',newline='') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(headers.split())
        for row in items:
            out.writerow([round(x,7) if isinstance(x,float) else x for x in row])

def calculate(rows):
    bounds=[]
    for row in rows:
        n=row['n']
        compatible=[x for x in range(n+1) if abs(x/n*100-row['grade3_percent'])<=.05]
        assert len(compatible)==1 and row['grade4_5']==0
        severe=compatible[0]
        row['severe']=severe
        assert severe==row['grade3_row']
        all_terms=row['serious_terms_affected_sum']+row['other_terms_affected_sum']
        posted=sum(row['grade'+str(i)+'_row'] for i in (1,2,3))
        assert all_terms==posted
        serious,related,any_ae=[row[k] for k in ['serious','related','any']]
        both_min=max(0,severe+serious-any_ae)
        both_max=min(serious,severe)
        bounds.append((row['arm'],n,severe,serious,both_min,both_max,severe-both_max,severe-both_min,
                       serious-both_max,serious-both_min,max(0,severe+related-any_ae),min(severe,related),all_terms,posted))
    save('bounds.csv','arm n severe serious both_min both_max severe_no_serious_min severe_no_serious_max serious_no_severe_min serious_no_severe_max severe_and_any_related_min severe_and_any_related_max sum_affected_across_terms sum_grade_rows',bounds)
    placebo,active=rows
    assert placebo['arm']=='Placebo' and active['arm']=='NIDO-361'
    tests=[]
    for key in ['severe','serious','any','related','serious_related']:
        tests.append((key,*contrast(active[key],active['n'],placebo[key],placebo['n'])))
    columns=' active_people active_n placebo_people placebo_n p_active p_placebo active_minus_placebo lo95 hi95 fisher_two_sided'
    save('contrasts.csv','outcome'+columns,tests)
    moves=[]
    for decrement in range(4):
        for increment in range(4-decrement):
            x=active['severe']-decrement
            y=placebo['severe']+increment
            moves.append((decrement+increment,decrement,increment,*contrast(x,active['n'],y,placebo['n'])))
    save('sensitivity.csv','changes active_decrement placebo_increment'+columns,moves)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--online',action='store_true')
    parser.add_argument('--registry',type=Path)
    parser.add_argument('--ctis',type=Path)
    args=parser.parse_args()
    with (P/'summary.csv').open() as f:
        rows=[{k:(v if k=='arm' else float(v) if k=='grade3_percent' else int(v)) for k,v in r.items()} for r in csv.DictReader(f)]
    if args.online or args.registry or args.ctis:
        reg=args.registry.read_bytes() if args.registry else get(REG)
        pdf=args.ctis.read_bytes() if args.ctis else get(json.loads(get(EU))['url'])
        verify(reg,pdf,rows)
    calculate(rows)
    print('Wrote group frequency bounds and aggregate sensitivity tables.')
