"""Sharp finite-group agreement bounds on sponsor-reported aggregates.
No imputation or participant files. Python standard library, 3.12.
Usage: python3 bounds.py [directory_containing_bars.csv]
"""
import csv
import sys
from itertools import combinations,product
from math import comb
from pathlib import Path
from fractions import Fraction
from collections import Counter

ACTIVE,CONTROL=17,8
FUNCTION=('walk','SBMAFRS','QoL_PF')
MARKERS=('CK','myoglobin','mAR')


def save(folder,name,rows):
    with (folder/(name+'.csv')).open('w') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader()
        for row in rows:
            w.writerow({k:(f'{float(v):.9g}' if isinstance(v,Fraction) else v) for k,v in row.items()})


def overlap(a,b,n):
    # Set sizes a and b in one roster of n.
    return max(0,a+b-n),min(a,b)


def tables(a,b,n):
    for x in range(min(a,b)+1):
        cells=[x,a-x,b-x,n+x-a-b]
        if min(cells)>=0:yield cells


def achieve(*sizes,n):
    # Enumerate feasible intersection sizes by adding one margin at a time.
    possible={n}
    for v in sizes:
        possible={j[0] for x in possible for j in tables(x,v,n)}
    assert min(possible)==max(0,sum(sizes)-(len(sizes)-1)*n)
    assert max(possible)==min(sizes)
    assert len(possible)==max(possible)-min(possible)+1
    return min(possible),max(possible)


def paired(data):
    # Every margin may have its own unavailable subjects. Favorable, other
    # and unavailable are three separate sets on the full allocation roster.
    rows=[]
    for group,n in [('treated',ACTIVE),('placebo',CONTROL)]:
        for marker,function in product(MARKERS,FUNCTION):
            x,a=data[marker,group]
            y,b=data[function,group]
            record=dict(group=group,roster=n,marker=marker,function=function,
                        observed_marker=x,observed_function=y)
            for label,l,r in [('both',a,b),('marker_fav_func_worse',a,y-b),
                              ('marker_other_func_fav',x-a,b),('both_other',x-a,y-b)]:
                lo,hi=overlap(l,r,n)
                matches=[t[0] for t in tables(l,r,n)]
                assert (lo,hi)==(min(matches),max(matches))
                record[label+'_min']=lo
                record[label+'_max']=hi
            if x==n==y:
                values=[Fraction(j,a)-Fraction(b-j,n-a) for j,*_ in tables(a,b,n)]
                record['within_arm_rate_gap_min']=min(values)
                record['within_arm_rate_gap_max']=max(values)
            else:record['within_arm_rate_gap_min']=record['within_arm_rate_gap_max']=''
            rows.append(record)
    return rows


def multiple(data):
    rows=[]
    for q in [('CK','mAR'),('mAR','walk','SBMAFRS'),('walk','SBMAFRS','QoL_PF'),
              ('CK','mAR','walk','SBMAFRS','QoL_PF')]+[('CK','mAR',k) for k in FUNCTION]:
        vals=[data[z,'treated'][1] for z in q]
        a,b=achieve(*vals,n=ACTIVE)
        rows.append(dict(group='treated',all_favorable='+'.join(q),min=a,max=b,denominator=ACTIVE))
    return rows


def contrasts(data):
    rows=[]
    for m in MARKERS+FUNCTION:
        n,a=data[m,'treated']
        k,b=data[m,'placebo']
        assert n==ACTIVE and k==6
        diff=lambda i:Fraction(a,n)-Fraction(b+i,CONTROL)
        rows.append(dict(measure=m,treated_fav=a,treated_n=n,placebo_fav=b,placebo_n=k,
                         difference_plotted=Fraction(a,n)-Fraction(b,k),
                         difference_all_min=diff(CONTROL-k),difference_all_max=diff(0)))
    return rows


def ranks(data):
    # No within-category ordering assumed. Enumerate treatment labels,
    # with distinct reductions ordered from largest to smallest. For a
    # placebo in zero-based rank j there are j - earlier placebo ranks
    # treated values above it.
    n,a=data['mAR','treated']
    k,b=data['mAR','placebo']
    assert (n,a,k,b)==(17,9,6,1)
    h=a+b
    dist=Counter()
    top=5
    ref=0
    total=0
    for pos in combinations(range(n+k),k):
        total+=1
        control_high=sum(j<h for j in pos)
        if pos[0]>=top and control_high<=b:ref+=1
        if control_high!=b:continue
        u=sum(j-i for i,j in enumerate(pos))
        dist['threshold_only',u]+=1
        if pos[0]>=top:dist['threshold_plus_top_five',u]+=1
    assert total==comb(n+k,k)
    assert ref==comb(n+k-h,k)+comb(h-top,1)*comb(n+k-h,k-1)
    rows=[]
    for rule in ('threshold_only','threshold_plus_top_five'):
        wins=[u for r,u in dist if r==rule]
        lo,hi=min(wins),max(wins)
        assert (lo,hi)==(a*(k-b)+(top*b if rule.endswith('five') else 0),a*k+(n-a)*(k-b))
        for extra in (0,CONTROL-k):
            n_pairs=n*(k+extra)
            high=hi+n*extra
            rows.append(dict(rule=rule,unseen_controls=extra,pairs=n_pairs,win_min=lo,win_max=high,
                             fraction_min=Fraction(lo,n_pairs),fraction_max=Fraction(high,n_pairs)))
    print('Uniform-label reference only, top five treated and at least nine treated among ten',
          ref,total,float(Fraction(ref,total)))
    return rows


def rounded():
    # Whole-percent rounding. No tie occurs at either target.
    return {target:[(a,n) for n in range(1,cap+1) for a in range(n+1)
                    if abs(Fraction(100*a,n)-target)<Fraction(1,2)]
            for target,cap in [(53,ACTIVE),(17,CONTROL)]}


def main(folder):
    with (folder/'bars.csv').open() as f:
        rows=list(csv.DictReader(f))
    data={(v['measure'],v['group']):(int(v['plotted']),int(v['favorable_side'])) for v in rows}
    assert len(data)==len(rows)==12
    assert all(int(v['plotted'])==int(v['favorable_side'])+int(v['other_side']) for v in rows)
    save(folder,'pairs',paired(data))
    save(folder,'joint',multiple(data))
    save(folder,'contrasts',contrasts(data))
    save(folder,'rank_bounds',ranks(data))
    print('Compatible ratios from rounded percentages alone',rounded())


if __name__=='__main__':
    if not __debug__:raise ValueError('Keep assertions enabled')
    main(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('results'))
