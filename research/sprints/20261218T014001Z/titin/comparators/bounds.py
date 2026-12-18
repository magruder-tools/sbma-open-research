"""U03. Order restrictions implied by grouped data. No simulation or patient records."""
from pathlib import Path
from math import ceil, floor
import numpy as np
import csv
root=Path(__file__).resolve().parent


def write(k,rows):
    with open(root/k,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        for r in rows:
            w.writerow({a:round(v,8) if type(v)==float else v for a,v in r.items()})


# Apply all nine ordinary Hyndman-Fan conventions to rank indices only.
# For any convex interpolant, lower endpoint cannot exceed the
# quantile and upper endpoint cannot be below it. No rows are estimated.
methods=['inverted_cdf','averaged_inverted_cdf','closest_observation','interpolated_inverted_cdf',
         'hazen','weibull','linear','median_unbiased','normal_unbiased']
sizes=[2,3,5,9,10,38,45,49,56,70,84,413,1791]
ranks=[]
for n in sizes:
    for q in (.25,.50,.75):
        z=[float(np.quantile(np.arange(1,n+1),q,method=m)) for m in methods]
        ranks.append(dict(n=n,quantile=q,at_most_Q=min(floor(x) for x in z),
                          at_least_Q=n+1-max(ceil(x) for x in z)))
write('ranks.csv',ranks)


def lower(n,q):
    return next(r['at_most_Q'] for r in ranks if r['n']==n and r['quantile']==q)


def higher(n,q):
    return next(r['at_least_Q'] for r in ranks if r['n']==n and r['quantile']==q)


def high(n,low,q1,q2,q3,top):
    # (Guaranteed lower endpoint in ALS, minimum count reaching or exceeding it)
    return [(low,n),(q1,higher(n,.25)),(q2,higher(n,.50)),
            (q3,higher(n,.75)),(top,1)]


def combine(*parts):
    cut=sorted({k for part in parts for k,v in part})
    return [(c,sum(max([0]+[v for k,v in part if k>=c]) for part in parts)) for c in cut]


def compare(label,n,sbma,als,factor=1.0,missing=False):
    # Every marker is oriented high for SBMA, including -creatinine.
    # SBMA pairs give upper endpoints and minimum cumulative counts.
    # A positive scale factor acts on all Swedish readings.
    assert sbma[-1][1]==45 and max(v for c,v in als)==n
    ns,na=(49,77) if missing else (45,n)
    previous=0
    reversals=0
    best_rate=1.
    for cutoff,count in sbma:
        assert count>previous
        bad=max([0]+[v for c,v in als if c>cutoff*factor])
        reversals+=(count-previous)*bad
        # Any threshold either misses these SBMA or includes these ALS.
        best_rate=min(best_rate,max(1-count/ns,1-bad/na))
        previous=count
    return dict(marker=label,swedish_factor=float(factor),mode='all_enrolled' if missing else 'measured',
                cases=ns,comparators=na,pairs=ns*na,strict_reversals_at_least=reversals,
                auc_at_most=1-reversals/(ns*na),min_sens_spec_at_most=best_rate)


# Dresden Table 3 and Supplementary Table 3. Relax each number by at least half
# of its last printed unit. In the supplement Mb is rounded to integers.
all_mb=high(49,20.5,38.55,63.15,107.95,765.5)
classic=high(38,21.5,39.5,62.5,98.5,765.5)
pma=high(9,34.5,59.5,89.5,132.5,206.5)
# For the two PLS measurements use only their reported minimum.
refined=all_mb+combine(classic,pma,[(20.5,2)])
all_t=high(56,3.5,11.95,18.45,35.75,247.5)
all_ck=high(70,11.5,79.95,146.35,347.85,1951.5)
all_cr=[(-108.5,70),(-78.5,lower(70,.75)),
        (-68.5,lower(70,.50)),(-59.5,lower(70,.25)),(-21.5,1)]
# Roos Table 2, lab paragraph. For two ambiguous counts retain both possibilities.
out=[]
for hit in (26,29):
    sbma=[(29.55,1),(72,45-hit),(428.5,45)]
    for name,n,a in [('pooled',49,all_mb),('refined',49,refined),('classic',38,classic),('PMA',9,pma)]:
        for f in [0.8,1.,1.1,1.2,1.24,1.25,1.3,1.4,1.49,1.5,1.6,2.]:
            out.append(compare(f'Mb_{name}_{hit}',n,sbma,a,f))
        if n==49:out.append(compare(f'Mb_{name}_{hit}',n,sbma,a,missing=True))
    # CK in microkat/L to IU/L. For normal CK use the larger age limit 6.7.
    c=[(1.35*60,1),(6.7*60,45-hit),(30.45*60,45)]
    for sel in [False,True]:
        out.append(compare('CK_'+str(hit),70,c,all_ck,missing=sel))
for key,n,s,a in [
    ('creatinine',70,[(-127.5,1),(-60,25),(-22.05,45)],all_cr),
    ('troponin_T',56,[(7.25,1),(14.5,6),(320.5,45)],all_t)]:
    for sel in [False,True]:
        out.append(compare(key,n,s,a,missing=sel))
write('limits.csv',out)
print('Subsets at the 72 boundary')
for q in (classic,pma,all_mb,refined):
    print(max(v for c,v in q if c>72))
print('Common thresholds, favorable rounding')
for r in out:
    if r['swedish_factor']==1 and (r['mode']=='measured' or 'refined_29' in r['marker']):
        print(r['marker'],r['mode'],r['strict_reversals_at_least'],
              round(r['auc_at_most'],5),round(r['min_sens_spec_at_most'],5))
print('Quartile at LMNp and median at PLS',lower(413,.25),higher(84,.5))
print('LMNp <= median and typical >= Q1',lower(413,.5),higher(1791,.25))
