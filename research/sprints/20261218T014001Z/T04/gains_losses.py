"""Partial identification of aggregate contributions. No rows for individuals."""
from pathlib import Path
from csv import DictReader,writer
from math import sqrt
import numpy as np
from scipy.optimize import milp, Bounds, LinearConstraint
P=Path(__file__).resolve().parent

def records(name):
    with (P/name).open() as f:
        return list(DictReader(f))

def group(row):
    return row['study'],row['arm'],int(row['week'])

def write(name,header,rows):
    with (P/name).open('w',newline='') as f:
        out=writer(f,lineterminator='\n')
        out.writerow(header.split())
        for line in rows:
            out.writerow([round(float(x),7) if isinstance(x,float) else x for x in line])

EXT={group(row):row for row in records('extremes.csv')}
COUNT={group(row):row for row in records('responses.csv')}
MOMENTS={k:[] for k in EXT}
for row in records('compatible_moments.csv'):
    if row['score']=='ALSFRS-R':
        MOMENTS[group(row)].append((int(row['sum']),int(row['sum_squares'])))

def identified(key, use_quantiles, use_moments):
    ext,cts=EXT[key],COUNT[key]
    n=int(cts['n'])
    changes=np.arange(int(ext['min_change']),int(ext['max_change'])+1)
    A,B=[],[]
    def rule(coeff,low,high=None):
        A.append(coeff)
        B.append([low,high if high is not None else low])
    rule(np.ones_like(changes),n)
    rule(changes<=int(cts['deterioration_1_cut']),int(cts['deterioration_1_count']))
    rule(changes<=int(cts['deterioration_2_cut']),int(cts['deterioration_2_count']))
    rule(changes>=int(cts['improvement_1_cut']),int(cts['improvement_1_count']))
    if use_quantiles:
        # Conservative inequalities, no interpolation assumptions beyond
        # at least floor(p n) on or below and floor((1-p)n) on or above.
        for p,title in [(.25,'q1'),(.5,'median'),(.75,'q3')]:
            q=int(ext[title])
            rule(changes<=q,int(p*n),n)
            rule(changes>=q,int((1-p)*n),n)
    possible=MOMENTS[key]
    S={s for s,q in possible}
    assert len(S)==1
    rule(changes,S.pop())
    if use_moments:
        qs=sorted({q for s,q in possible})
        assert qs==list(range(qs[0],qs[-1]+1,2))
        rule(changes**2,qs[0],qs[-1]) # parity automatic at a fixed sum
    lower=np.zeros_like(changes)
    lower[[0,-1]]=1
    mat=np.array(A,float)
    b=np.array(B,float)
    domain=Bounds(lower,n)
    constraints=LinearConstraint(mat,b[:,0],b[:,1])
    def optimize(objective,maximize):
        result=milp(c=(-1 if maximize else 1)*objective,integrality=1,
                    constraints=constraints,bounds=domain,options={'mip_rel_gap':0})
        assert result.success, (key,result.message)
        weights=np.rint(result.x).astype(int)
        assert ((mat@weights>=b[:,0])&(mat@weights<=b[:,1])).all() and all(weights>=lower)
        return int(objective@weights)
    gain=changes.clip(min=0)
    lo,hi=optimize(gain,False),optimize(gain,True)
    total=possible[0][0]
    # All solutions have G-L=total, so the extrema move together.
    return n,total,lo,hi,lo-total,hi-total

details=[]
contrasts=[]
for name,percentiles,variances in [('sum_only',False,False),('sum_and_squares',False,True),('plus_quantiles',True,True)]:
    groups={}
    for key in EXT:
        groups[key]=identified(key,percentiles,variances)
        details.append((name,*key,*groups[key]))
    for arm in ('placebo','active'):
        for week in (24,48):
            M,x,P0,P1,N0,N1=groups['06DB',arm,week]
            n,y,p0,p1,l0,l1=groups['11DB',arm,week]
            less_gain_lo,less_gain_hi=P0/M-p1/n,P1/M-p0/n
            more_loss_lo,more_loss_hi=l0/n-N1/M,l1/n-N0/M
            gap=x/M-y/n
            assert abs(gap-less_gain_lo-more_loss_hi)<1e-10
            assert abs(gap-less_gain_hi-more_loss_lo)<1e-10
            contrasts.append((name,arm,week,gap,less_gain_lo,less_gain_hi,more_loss_lo,more_loss_hi))
write('gain_loss_totals.csv','constraints study arm week n sum gain_lo gain_hi loss_lo loss_hi',details)
write('gain_loss_bounds.csv','constraints arm week gap_early_minus_late less_gain_lo less_gain_hi more_loss_lo more_loss_hi',contrasts)

# Simpler separate proof, insensitive to rounding, all 48-week placebo rows.
early=COUNT['06DB','placebo',48]
late=COUNT['11DB','placebo',48]
assert (int(early['n']),int(late['n']))==(98,42)
f=abs(int(EXT['06DB','placebo',48]['min_change']))
g=int(EXT['11DB','placebo',48]['max_change'])
n2,n3=[int(early[s]) for s in ['deterioration_1_count','deterioration_2_count']]
ng=int(late['improvement_1_count'])
mu_early_min=-.25
mu_late_max=-1.375
early_min_loss=(n2*2+n3+(f-3))/98
early_min_gain=early_min_loss+mu_early_min
late_max_gain=g*ng/42
late_min_gain=(g+ng-1)/42
late_min_loss=late_min_gain-mu_late_max
early_max_loss=(sqrt((97/98)*2.405**2+mu_early_min**2)-mu_early_min)/2
write('simple_bounds.csv','component earlier_bound later_bound lower_bound_gap',
      [('less_gain',early_min_gain,late_max_gain,early_min_gain-late_max_gain),
       ('more_loss',early_max_loss,late_min_loss,late_min_loss-early_max_loss)])
print('Verified aggregate constraints and rounded-moment inequalities.')
