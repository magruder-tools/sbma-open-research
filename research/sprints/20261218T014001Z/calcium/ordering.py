"""P61r. Is a common monotone score possible with unknown overlap and bounded errors?
Sort only anonymous sets of measurements. No matching or linkage is reported.
"""
from report import *
from itertools import combinations,permutations
from math import comb


def analytes(folder):
    tab={m:(x,y) for m,x,y,*_ in workbook(folder)}
    s=tab['sln'];a=tab['serca1']
    assert list(map(len,(*s,*a)))==[4,4,4,5]
    assert min(np.hstack([*s,*a]))>0
    return s,a


def words(n,m):
    # All possible binary label strings, controls in n slots, cases in the others.
    i=np.array(list(combinations(range(n+m),n)))
    mask=np.zeros((len(i),n+m),dtype=bool)
    mask[np.arange(len(i))[:,None],i]=True
    assert len(mask)==comb(n+m,n)
    return mask


def cost(pair,n,m,slow=False,mode='log'):
    # For each order of group labels, try all subsets in within-label order.
    # For validation, allow arbitrary permutations of each label's values too.
    fn=permutations if slow else combinations
    if mode=='log':x,y=[np.log(np.sort(v))for v in pair]
    else:x,y=[np.sort(v)/np.mean(np.hstack(pair))for v in pair]
    x=np.array(list(fn(x,n)));y=np.array(list(fn(y,m)))
    nr=len(x)*len(y)
    v=np.empty((nr,n+m))
    j=np.repeat(x,len(y),axis=0);k=np.tile(y,(len(x),1))
    a=[]
    for w in words(n,m):
        v[:,w]=j
        v[:,~w]=k
        errors=np.max(np.maximum.accumulate(v,axis=1)-v,axis=1)*.5
        a.append(errors.min())
    return np.asarray(a)


def necessary_by_pairs(s,a,n,m,c):
    # A lower bound on discordant common pairs from strict forced order only.
    # Minimize the number of opposing strict comparisons separately by marker.
    x=np.sort(s[0])[-n:];y=np.sort(s[1])[:m]
    b=np.sort(a[0])[:n];d=np.sort(a[1])[-m:]
    forced_s=np.sum(y[:,None]>x*c**2)
    forced_a=np.sum(d[:,None]*c**2<b)
    return int(max(0,forced_s+forced_a-n*m))


def audit(folder,out):
    inputs(folder)
    s,a=analytes(folder)
    assert np.sum(s[1][:,None]>s[0])==16
    assert np.sum(a[1][:,None]>=a[0])==2
    rows=[]
    for n in range(1,5):
        for m in range(1,5):
            u=cost(s,n,m);v=cost(a,n,m)
            # No need for the within-label ordering shortcut on this small example.
            assert np.allclose(u,cost(s,n,m,True),atol=1.e-11)
            assert np.allclose(v,cost(a,n,m,True),atol=1.e-11)
            e=np.maximum(u,v).min()
            only_s=np.exp(u[v<1.e-12].min())
            only_a=np.exp(v[u<1.e-12].min())
            joint=np.exp(e)
            assert joint<=min(only_s,only_a)+1.e-8
            def prunable():
                hits=[i+j for i,j,_,_,_,q,*_ in rows if i<=n and j<=m and q<1+1.e-8]
                if joint<1+1.e-8:hits.append(n+m)
                return n+m-max([n,m]+hits)
            low=[necessary_by_pairs(s,a,n,m,c) for c in [1,1.1,1.25,1.5,2,3]]
            for q,h in zip([1,1.1,1.25,1.5,2,3],low):
                if h>0:assert joint>q-1.e-9
            rows.append([n,m,n*m,8-n,9-m,joint,only_s,only_a,prunable(),*low])
    cols='controls cases pairs control_union case_union factor sln_only serca_only min_drop pair1 pair1_1 pair1_25 pair1_5 pair2 pair3'
    z=pd.DataFrame(rows,columns=cols.split())
    out.mkdir(parents=True,exist_ok=True)
    z.to_csv(out/'ordering.csv',index=False,float_format='%.10g')
    print(z.round(4).to_string(index=False))


if __name__=='__main__':audit(*map(Path,sys.argv[1:3]))
