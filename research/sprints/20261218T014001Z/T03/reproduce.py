"""m-SBMAFRS scale arithmetic. No individual data or synthesized patient records."""
from pathlib import Path
import argparse,csv,json
from fractions import Fraction as F
from math import ceil,floor,sqrt
from urllib.request import urlopen
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
P=Path(__file__).resolve().parent
URL='https://clinicaltrials.gov/api/v2/studies/NCT06411912'
def verify(rows):
    with urlopen(URL,timeout=60) as source:
        study=json.load(source)
    result=study['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'][3]
    assert 'Change From Baseline' in result['title'] and 'm-SBMAFRS' in result['title']
    assert '30 (normal)' in result['description'] and '4 (normal)' in result['description']
    assert result['paramType']=='MEAN' and result['dispersionType']=='Standard Deviation'
    for r in rows:
        g=next(g['id'] for g in result['groups'] if g['title']==r['arm'])
        c=next(c for c in result['classes'] if c['title'].endswith(r['visit']))
        n=next(p['value'] for p in c['denoms'][0]['counts'] if p['groupId']==g)
        m=next(p for p in c['categories'][0]['measurements'] if p['groupId']==g)
        assert [n,m['value'],m['spread']]==[r['n'],r['mean'],r['sd']]
    print('Verified printed means, SDs and visit-specific denominators.')
def save(name,cols,rows):
    with (P/name).open('w',newline='') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(cols.split())
        out.writerows(rows)

def possible(n,mean,sd,unit):
    # Integer-scale sums and sums of squares corresponding to the reported numbers.
    m,s=F(mean),F(sd)
    lo,hi=(m-F(1,20))/unit,(m+F(1,20))/unit
    a,b=(s-F(1,200))/unit,(s+F(1,200))/unit
    for S in range(ceil(lo*n),floor(hi*n)+1):
        qmin=a*a*(n-1)+F(S*S,n)
        qmax=b*b*(n-1)+F(S*S,n)
        for Q in range(ceil(qmin),floor(qmax)+1):
            if (Q-S)%2==0: yield S,Q

def optimize(n,S,Q,limits,sign):
    scores=np.arange(limits[0],limits[1]+1)
    matrix=np.array([np.ones_like(scores),scores,scores**2])
    totals=np.array([n,S,Q])
    indicator=(scores>0).astype(int)
    result=milp(c=indicator*sign,integrality=1,bounds=Bounds(0,n),
                constraints=LinearConstraint(matrix,totals,totals),options={'mip_rel_gap':0})
    if result.status==2:return None
    assert result.success
    counts=np.rint(result.x).astype(int)
    assert np.array_equal(matrix@counts,totals) and min(counts)>=0
    return int(indicator@counts)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--online',action='store_true')
    args=parser.parse_args()
    with (P/'printed.csv').open() as f:rows=list(csv.DictReader(f))
    if args.online:verify(rows)
    output=[]
    for r in rows:
        n=int(r['n'])
        baseline=r['visit']=='Baseline'
        limits=(0,24) if baseline else (-24,24)
        narrow=(4,20) if baseline else (-4,4)
        maxsd=sqrt(n)*(float(r['mean'])+.05)
        raw_possible=int(maxsd>=float(r['sd'])-.005)
        for unit in (F(1),F(5,4)):
            pairs=list(possible(n,r['mean'],r['sd'],unit))
            lo=[];hi=[];bounded=0
            for S,Q in pairs:
                mn=optimize(n,S,Q,limits,1)
                if mn is None:continue
                lo.append(mn)
                hi.append(optimize(n,S,Q,limits,-1))
                bounded+=int(optimize(n,S,Q,narrow,0) is not None)
            output.append((r['arm'],r['visit'],n,float(unit),len(pairs),len(lo),bounded,
                           min(lo) if lo and not baseline else '',max(hi) if hi and not baseline else '',
                           round(maxsd,4),raw_possible))
    save('tests.csv','arm visit n unit candidate_moments feasible_moments feasible_narrow_moments min_positive max_positive sd_bound_nonnegative passes_nonnegative_necessary_check',output)
    print('Verified moment and integer support checks.')
