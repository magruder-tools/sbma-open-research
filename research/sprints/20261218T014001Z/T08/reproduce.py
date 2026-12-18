"""Check possible event classes and empirical classification counts."""
import csv
from fractions import Fraction as F
from math import ceil,floor,sqrt
from pathlib import Path
from scipy.stats import beta
P=Path(__file__).resolve().parent
def write(name,header,rows):
    with (P/name).open('w',newline='') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(header.split())
        for row in rows:
            out.writerow([round(float(a),6) if isinstance(a,float) else a for a in row])

def counts(n,rate):
    # Two decimal reporting, allow ties either way.
    return [k for k in range(n+1) if abs(F(k,n)-F(rate))<=F(1,200)]

def bound(n,mean,sd):
    # Integer sums and sum of squares with nearest hundredth bins.
    m,s=F(mean),F(sd)
    r=F(1,200)
    for S in range(ceil(n*(m-r)),floor(n*(m+r))+1):
        lo=(n-1)*(s-r)**2+F(S**2,n)
        hi=(n-1)*(s+r)**2+F(S**2,n)
        for Q in range(ceil(lo),floor(hi)+1):
            if (Q-S)%2==0: yield S,Q

def interval(k,n):
    return float(beta.ppf(.025,k,n-k+1)) if k else 0.,float(beta.ppf(.975,k+1,n-k)) if k<n else 1.

def stats(rule,case,tp,tn):
    fp=32-tn
    return (rule,case,tp,18-tp,fp,tn,tp/18,*interval(tp,18),tn/32,*interval(tn,32),
            tp/(tp+fp),*interval(tp,tp+fp),tn/(tn+18-tp),(tp/18+tn/32)/2)
with (P/'printed.csv').open() as f:
    printed=list(csv.DictReader(f))
scenarios=[]
classifications=[stats('usual_aid','fallers',15,18)]
for r in printed:
    for case in ('fallers','nonfallers'):
        n,m=(18,32) if case=='fallers' else (32,18)
        sa=counts(n,r['sensitivity'])
        sp=counts(m,r['specificity'])
        possible_a=[i for i in range(1,n+1) if counts(i,r['sensitivity'])]
        possible_b=[j for j in range(1,m+1) if counts(j,r['specificity'])]
        scenarios.append((r['rule'],case,n,m,' '.join(map(str,sa)),' '.join(map(str,sp)),
                          int(bool(sa and sp)),' '.join(map(str,possible_a)),' '.join(map(str,possible_b))))
        for x in sa:
            for y in sp:
                tp,tn=(x,y) if case=='fallers' else (y,x)
                classifications.append(stats(r['rule'],case,tp,tn))
write('orientations.csv','rule plotted_positive n_pos n_neg possible_sens_numerator possible_spec_numerator both_compatible candidate_pos_denominators candidate_neg_denominators',scenarios)
write('classifications.csv','rule plotted_positive tp fn fp tn sensitivity lo_sensitivity hi_sensitivity specificity lo_specificity hi_specificity ppv lo_ppv hi_ppv npv balanced_accuracy',classifications)
assert len(classifications)==4
rows=[]
for name,n,mean,sd in [('fallers',18,'12.28','2.76'),('nonfallers',32,'15.09','3.53')]:
    for i in range(2,n+1):
        for S,Q in bound(i,mean,sd):
            rows.append((name,i,S,Q,int(bool(counts(i,'0.69'))),int(bool(counts(i,'0.67')))))
write('integer_moments.csv','AMAT_endurance candidate_n sum sum_squares compatible_069 compatible_067',rows)

# Utility equals tp - w*fp. A rule weakly dominates another if the linear
# inequality holds. Store intersections of all inequalities for w >= 0.
def better_than_defaults(tp,fp):
    lo,hi=0.,float('inf')
    for t0,f0 in [(0,0),(18,32),(15,14)]:
        diff=fp-f0
        if diff<0: lo=max(lo,(tp-t0)/diff)
        if diff>0: hi=min(hi,(tp-t0)/diff)
        if diff==0 and tp<t0: return None
    return (lo,hi) if lo<=hi else None

windows=[]
def add(name,tp,fp):
    span=better_than_defaults(tp,fp)
    windows.append((name,tp,fp,*(span or ('','')),int(bool(span))))
for row in classifications[1:]:
    add(row[0],row[2],row[4])
for name,dt,df in [('one_more_true_positive',1,0),('one_less_true_positive',-1,0),
                   ('one_more_false_positive',0,1),('one_less_false_positive',0,-1)]:
    add('TUG_'+name,12+dt,12+df)
write('flag_comparison.csv','rule tp fp min_w max_w ever_ties_or_beats_defaults',windows)
print('Wrote class orientation, integer, classification and decision checks.')
