"""B08j. Aggregate constraints on a correlation, conditional on the count definition.
No attempt to reconstruct participants. Enumerate sums and sums of squares only.
"""
from aggregate import save
import math,itertools
from decimal import Decimal as D
from scipy.stats import t
from math import sqrt
def stats(n,mean,sd,radius='.05'):
    # integer scores, sample SD, outward rounding at half a final digit
    m,s,h=D(mean),D(sd),D(radius)
    for S in range(math.ceil(n*(m-h)),math.floor(n*(m+h))+1):
        off=D(S*S)/n
        lo=math.ceil((n-1)*(s-h)**2+off)
        hi=math.floor((n-1)*(s+h)**2+off)
        for Q in range(lo,hi+1):
            if (Q-S)%2==0:yield S,Q
def allmoments():
    common=set(stats(104,'48.2','4.2'))
    for plus,minus in itertools.product(stats(18,'49.5','3.2'),stats(86,'48.0','4.3')):
        if (plus[0]+minus[0],plus[1]+minus[1]) in common:yield plus+minus
def partitions(e,minx=1):
    if e==0:
        yield ()
    for x in range(minx,e+1):
        for t in partitions(e-x,x):yield (x,)+t
def pvalue(r,n,adjusted=0):
    df=n-2-adjusted
    return 2*t.sf(abs(r)*sqrt(df/(1-r*r)),df)
def main():
    moments=list(allmoments())
    base=[]
    detailed={e:[] for e in range(1,10)}
    for P,P2,R,R2 in moments:
        S=P+R;u=S/104;A=P2+R2-S*S/104
        sx=sqrt(A/103)
        first=P-18*u
        rb=first/sqrt(A*(18-18**2/104))
        sig1=(P2-P*P/18)/17;sig0=(R2-R*R/86)/85
        ttest=(P/18-R/86)/sqrt(sig1/18+sig0/86)
        df=(sig1/18+sig0/86)**2/((sig1/18)**2/17+(sig0/86)**2/85)
        equal=(P/18-R/86)/sqrt((17*sig1+85*sig0)/102*(1/18+1/86))
        base.append(dict(cag_mean=u,cag_sd=sx,binary_r=rb,pearson_p=pvalue(rb,104),
                       welch_p=2*t.sf(ttest,df),equal_p=2*t.sf(equal,102)))
        for e,ls in detailed.items():
            for z in partitions(e):
                ss=sum(x*x for x in z)
                B=18+2*e+ss-(18+e)**2/104
                scale=sqrt(A*B)
                low=.1935*scale+e*u-first
                high=.1945*scale+e*u-first
                # Integer event-weighted sum M over extra fracture contributions.
                for M in range(math.ceil(low-1e-10),math.floor(high+1e-10)+1):
                    if M%math.gcd(*z):continue
                    # Cauchy within the 18 positive histories, conditional on event counts.
                    if (M-e*P/18)**2>(P2-P**2/18)*(ss-e**2/18)+1e-8:continue
                    r=(first+M-e*u)/scale
                    assert .1935-1e-9<=r<=.1945+1e-9
                    ls.append(dict(extra_length=M/e,extra_share=(M-e*u)/(first+M-e*u),r=r))
    a=[]
    for k in base[0]:
        v=[r[k] for r in base]
        a.append(dict(metric=k,lower=min(v),upper=max(v),moment_combinations=len(base)))
    save('binary',a)
    rows=[]
    for e,ls in detailed.items():
        # Bound independent of the integer-score assumption. At least e extra squared counts.
        covariance_min=.1935*4.15*sqrt(103*(18+3*e-(18+e)**2/104))
        first_max=18*(49.55-48.15)
        r=dict(extra_events=e,continuous_lower=48.15+(covariance_min-first_max)/e,
             continuous_share_min=1-first_max/covariance_min)
        for k in ['extra_length','extra_share']:
            z=[v[k] for v in ls]
            r[k+'_lower']=min(z) if z else ''
            r[k+'_upper']=max(z) if z else ''
        rows.append(r)
    # Only the overall lower bounds are useful for the research question.
    # Do not publish any fine conditional subgroup estimates.
    aggregate=[]
    for key in ['continuous_lower','continuous_share_min','extra_length_lower','extra_share_lower']:
        aggregate.append(dict(metric=key,lower=min(r[key] for r in rows if r[key]!='')))
    save('repeat_contribution',aggregate)
    rows=[]
    for tag,r,h in [('fracture_count',.194,.0005),('vitamin_D',-.30,.005),('pentosidine',-.23,.005)]:
        for nlab,u in [('small_abs',abs(r)-h),('printed',abs(r)),('large_abs',abs(r)+h)]:
            p=pvalue(u,104)
            rows.append(dict(row=tag,end=nlab,abs_r=u,nominal_p=p,bonferroni_25=min(25*p,1)))
    save('family',rows)
    print('Required |r| for 25 comparisons:',t.isf(.05/50,102)/sqrt(t.isf(.05/50,102)**2+102))
if __name__=='__main__':main()
