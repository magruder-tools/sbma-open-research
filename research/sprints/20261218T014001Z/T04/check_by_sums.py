"""Independent exact enumeration of 48-week placebo *aggregate* sums only."""
import csv
from pathlib import Path
P=Path(__file__).resolve().parent

def moments(count,low,high):
    # At least one occurrence of the printed upper extreme.
    pairs={(high,high**2)}
    for _ in range(count-1):
        pairs={(s+x,q+x**2) for s,q in pairs for x in range(low,high+1)}
    return pairs

def band_value(k,nlow,nmid,low):
    # k-th order statistic inside a 3-value band
    return low+int(k>nlow)+int(k>nlow+nmid)

def early():
    # n=98. 16 losses of >=3, 14 losses of 2 and 20 gains of >=2 leave
    # 48 in the band -1,0,+1. S=-15 and Q=563.
    positive=moments(20,2,6)
    negative=moments(16,3,7)
    for g,qg in positive:
        for l,ql in negative:
            l+=14*2
            ql+=14*4
            diff=-15-g+l
            total=563-qg-ql
            if not abs(diff)<=total<=48 or (total+diff)%2:
                continue
            up,down=(total+diff)//2,(total-diff)//2
            median_ok=sum(band_value(i,down,48-total,-1) for i in [19,20])==0
            yield g+up,l+down,20+up,30+down,median_ok

def late():
    # n=42. 13 losses of >=3 and 6 gains of >=1 leave 23 in -2,-1,0.
    # S=-58 and Q=270.
    positive=moments(6,1,3)
    negative=moments(13,3,8)
    for g,qg in positive:
        for l,ql in negative:
            d=58+g-l
            q=270-qg-ql
            if (q-d)%2:
                continue
            two=(q-d)//2
            one=d-2*two
            if min(one,two)<0 or one+two>23:
                continue
            median_ok=sum(band_value(i,two,one,-2) for i in [8,9])==-2
            yield g,l+d,6,13+two+one,median_ok

with (P/'gain_loss_totals.csv').open() as f:
    reference={r['study']:r for r in csv.DictReader(f) if r['constraints']=='sum_and_squares'
               and r['week']=='48' and r['arm']=='placebo'}
with (P/'sum_check.csv').open('w',newline='') as f:
    out=csv.writer(f,lineterminator='\n')
    out.writerow('study week arm require_median gain_lo gain_hi loss_lo loss_hi improved_lo improved_hi declined_lo declined_hi'.split())
    for k,source in [('06DB',early),('11DB',late)]:
        for require in (False,True):
            options=[row[:4] for row in source() if row[4] or not require]
            stats=[val for col in zip(*options) for val in (min(col),max(col))]
            if not require:
                assert stats[:4]==[int(reference[k][x]) for x in ['gain_lo','gain_hi','loss_lo','loss_hi']]
            out.writerow([k,48,'placebo',require,*stats])
print('Both placebo aggregate moment ranges confirmed independently.')
