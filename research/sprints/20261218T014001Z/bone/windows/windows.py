"""B10a. Published aggregates. No linkage of participants or individual records."""
from pathlib import Path
from fractions import Fraction
from math import comb,sqrt
import csv
from scipy.stats import fisher_exact
from scipy.stats.contingency import odds_ratio
def save(name,a):
    p=Path(__file__).resolve().parent/'results'
    p.mkdir(exist_ok=True)
    with (p/(name+'.csv')).open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(a[0].keys()),lineterminator='\n')
        w.writeheader()
        w.writerows(a)
def raw(a,b,m,n):
    # a among m people and b among n people. Exact two-sided Fisher probability.
    assert 0<=a<=m and 0<=b<=n
    t=a+b
    maxmass=comb(m,a)*comb(n,b)
    tail=sum(z for j in range(max(0,t-n),min(m,t)+1) if (z:=comb(m,j)*comb(n,t-j))<=maxmass)
    p=float(Fraction(tail,comb(m+n,t)))
    tab=[[a,m-a],[b,n-b]]
    f=fisher_exact(tab)
    assert abs(f.pvalue-p)<1e-10
    ci=odds_ratio(tab).confidence_interval()
    return dict(group1=a,n1=m,group2=b,n2=n,risk_diff=a/m-b/n,risk_ratio=(a/m)/(b/n),
        sample_or=f.statistic,conditional_lo=ci.low,conditional_hi=ci.high,p_fisher=p)
def main():
    # Tables 2 and S4, text p.7, and Discussion p.9. Site totals independently sum the fracture counts.
    assert sum([16,7,3,2,0,1,0,0,0])==29
    assert sum([22,5,5,2,1,0,0,0,3])==38
    assert 29+38==67
    pre=[20,1];during=[27,2];ever=[42,3];n=[109,21]
    both=[a+b-c for a,b,c in zip(pre,during,ever)]
    assert both==[5,0]
    y=[dict(window=s,**raw(*counts,*n)) for s,counts in [
        ('before',pre),('during',during),('ever',ever)]]
    y.append(dict(window='first_during_without_prior',**raw(ever[0]-pre[0],ever[1]-pre[1],n[0]-pre[0],n[1]-pre[1])))
    y.append(dict(window='during_by_history_sbma_only',**raw(both[0],during[0]-both[0],pre[0],n[0]-pre[0])))
    save('windows',y)
    rows=[]
    for k in range(21):
        # Fixed before and during, vary union.
        rows.append(dict(assumed_both=k,implied_ever=47-k,**raw(k,27-k,20,89)))
    save('overlap_sensitivity',rows)
    # Split the 11 excess event counts (38 minus 27) between the two strata.
    z=[]
    for j in range(12):
        e1=5+j
        e2=38-e1
        r=(e1/20)/(e2/89)
        z.append(dict(extra_to_history=j,events_history=e1,events_no_history=e2,
                      ratio_events_per_person=r))
    save('counts',z)
if __name__=='__main__':main()
