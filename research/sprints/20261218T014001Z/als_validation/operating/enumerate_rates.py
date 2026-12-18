"""P53. Published aggregate figures only. Derived counts subject to assumptions."""
from pathlib import Path
from itertools import product
import csv, math, sys
from scipy.stats import binomtest, fisher_exact
out=Path(sys.argv[1])
def interval(a,n):
    lo,hi=binomtest(a,n).proportion_ci(confidence_level=.95,method='exact')
    return (a/n,lo,hi)


def solutions(m,n,acc):
    # acc in thousandths, balanced accuracy rounded to nearest, half up
    return [(a,b) for a in range(m+1) for b in range(n+1)
          if (2*acc-1)*m*n <= 1000*(a*n+(n-b)*m) < (2*acc+1)*m*n]


def calc(m,n,acc):
    choices=solutions(m,n,acc)
    for a in sorted(set(z[0]for z in choices)):
        x=[z[1]for z in choices if z[0]==a]
        print(m,n,acc,a,min(x),max(x))
    return choices


data=[('Testing',48,74,893),('Extra',14,32,964),('UKB',13,23601,881)]
s=[calc(m,n,x)for _,m,n,x in data]
joint=list(product(*s))
pairs=[v for v in joint if sum(a for a,b in v)==62 and sum(b for a,b in v)==159]
assert pairs==[((39,2),(13,0),(10,157))]
rows=[]
for (name,m,n,_),(a,b)in zip(data+[('Overall',75,23707,0)],pairs[0]+((62,159),)):
    assert m>=a and n>=b
    r=dict(group=name,TP=a,FN=m-a,FP=b,TN=n-b,balanced=.5*(a/m+1-b/n),F1=2*a/(m+a+b))
    for k,i,j in [('sensitivity',a,m),('positive_control_fraction',b,n),('case_fraction_in_positive_calls',a,a+b)]:
        r[k],r[k+'_lo'],r[k+'_hi']=interval(i,j)
    rows.append(r)
with (out/'reconstruction.csv').open('w')as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
print('UKB',rows[2])
print('separate broad code group',interval(22,355))
# Test tolerating differences between combined and separately tabulated calls.
sensitivity=[]
for t in [0,1,2,3,5,10]:
    ok=[v for v in joint if abs(sum(a for a,b in v)-62)+abs(sum(b for a,b in v)-159)<=t]
    prec=[a/(a+b)for v in ok for a,b in v[2:]]
    fp=[v[2][1]for v in ok]
    sensitivity.append(dict(max_total_shift=t,possibilities=len(ok),UKB_FP_min=min(fp),UKB_FP_max=max(fp),
               UKB_sample_precision_min=min(prec),UKB_sample_precision_max=max(prec)))
print(sensitivity[:4])
with (out/'sensitivity.csv').open('w')as f:
    w=csv.DictWriter(f,fieldnames=list(sensitivity[0]))
    w.writeheader()
    w.writerows(sensitivity)
m=22/355
v=157/23601
rr=m/v
se=math.sqrt(1/22-1/355+1/157-1/23601)
print('RR, log Wald CI',rr,rr*math.exp(-1.96*se),rr*math.exp(1.96*se))
print('Fisher',fisher_exact([[22,333],[157,23444]]))
# Restrict to the documented UKB candidate filter and balanced accuracy only.
u=[(a,b) for a,b in s[2] if b<500 and 13-a<=3]
print('filter only',min(u),max(u),'RR low',m/(max(b for a,b in u)/23601))
# Pooled comparisons and implied AUC of pairs from two different sets
a=[.9617,.9978,.9913]
w=[m*n for _,m,n,x in data]
W=75*23707
different=(.9828*W-sum(x*y for x,y in zip(a,w)))/(W-sum(w))
print('mean AUC, pooled fraction of different-set pairs, implied different-set AUC',sum(a)/3,1-sum(w)/W,different)
print('Different-set AUC half-width due to rounding',.00005*(W+sum(w))/(W-sum(w)))
