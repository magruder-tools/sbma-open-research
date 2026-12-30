"""Independent first-period proof using nonnegative integer frequency tables.
Work only with histograms of the randomized-period outcome. No cross-period linkage.
"""
from tables import *
from collections import Counter
from itertools import product
from scipy.stats import fisher_exact

def options(n,mu,s):
    # No mid-point rounding assumptions needed for these three SDs.
    S=int(round(n*mu))
    assert abs(S/n-mu)<.005
    qs=[q for q in range(0,100) if n*q>=S*S and abs(math.sqrt((q-S*S/n)/(n-1))-s)<.005]
    assert len(qs)==1
    return n,S,qs[0]

def hist(n,s,q):
    # Use the first three raw moments (including n), with increments up to sqrt(q).
    # Outside [-1,0,1] choose bin frequencies. The remaining three are determined.
    bins=[i for i in range(-math.isqrt(q),math.isqrt(q)+1) if abs(i)>1]
    v=[]
    for f in product(*(range(q//(i*i)+1) for i in bins)):
        b=sum(i*c for i,c in zip(bins,f))
        a=sum(i*i*c for i,c in zip(bins,f))
        if (q-a+s-b)%2:continue
        w=Counter(dict(zip(bins,f)))
        w[1]=(q-a+s-b)//2;w[-1]=(q-a-s+b)//2;w[0]=n-sum(w.values())
        if min(w.values())>=0:v.append(+w)
    assert len(v)==1
    return v[0]

def randomization(pool,selected,observed):
    # Hypothetical complete randomization. Actual allocation was stratified.
    counts=Counter({(0,0):1})
    for value,freq in pool.items():
        nxt=Counter()
        for (size,sm),c in counts.items():
            for k in range(freq+1):
                nxt[(size+k,sm+value*k)]+=c*math.comb(freq,k)
        counts=nxt
    total=sum(pool.values())
    den=math.comb(total,selected)
    assert sum(c for (k,s),c in counts.items() if k==selected)==den
    net=sum(a*f for a,f in pool.items())
    score=lambda s:abs(s*total-net*selected)
    num=sum(c for (k,s),c in counts.items() if k==selected and score(s)>=score(observed))
    return num,den,num/den

def run(cache,out):
    a,_,q,*_=read(cache)['ALSFRS_R']
    p=options(10,*a[0,0,2]);m=options(10,*a[1,0,2]);h=options(5,*q[1,0])
    u=tuple(x-y for x,y in zip(m,h))
    P=hist(*p);M=hist(*u)+hist(*h)
    def total(v,fn):return sum(c for t,c in v.items() if fn(t))
    g1,g0=[total(w,lambda t:t>0) for w in [M,P]]
    assert g1==4 and g0==0
    k,n,r=randomization(M+P,10,m[1])
    save(out,'randomization',[dict(endpoint='ALSFRS_R',first_M_gain=g1,first_P_gain=g0,
         first_M_decline=total(M,lambda t:t<0),first_P_decline=total(P,lambda t:t<0),
         fisher_two_sided=fisher_exact([[g1,10-g1],[g0,10-g0]]).pvalue,
         assignments=n,absolute_mean_at_least_observed=k,unstratified_permutation_p=r)])
if __name__=='__main__':run(*inputs())
