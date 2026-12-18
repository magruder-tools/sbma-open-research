"""P61c. Between-muscle contrasts with completely unknown within-mouse covariance.
The model is an ordinary two-group Student comparison of paired muscle differences.
"""
from reported import *
from itertools import combinations


def get_interaction(r,s):
    def change(row):
        return float(row.mean1)-float(row.mean0)
    diff=change(r)-change(s)
    uncertainty=sum(err(k)for k in [r.mean0,r.mean1,s.mean0,s.mean1])
    # For each genotype use every correlation in [-1,1]. Endpoints suffice.
    lo=[];hi=[];roundedlo=[];roundedhi=[]
    for col in ['sd0','sd1']:
        a,b=r[col],s[col]
        e=err(a)+err(b)
        lo.append(abs(float(a)-float(b)))
        hi.append(float(a)+float(b))
        roundedlo.append(max(0,lo[-1]-e))
        roundedhi.append(hi[-1]+e)
    pmin=student(diff,*lo)
    pmax=student(diff,*hi)
    pmin_r=student(abs(diff)+uncertainty,*roundedlo)
    pmax_r=student(max(0,abs(diff)-uncertainty),*roundedhi)
    # A Welch test has the same standard error and <= 4 degrees of freedom at n=3.
    # These endpoints also provide a conservative lower p bound for that test.
    assert pmin_r<=pmin<=pmax<=pmax_r
    return [r.model,r.muscle,s.muscle,diff,*lo,*hi,pmin,pmax,pmin_r,pmax_r]


def run(path,out):
    files(path)
    a=tables(path)
    x=a[a.measure=='fragment']
    assert len(x)==6
    f=fragmentation(x)
    contrasts=[]
    for k in MODELS:
        g=x[x.model==k]
        for i,j in combinations(g.index,2):
            contrasts.append(get_interaction(g.loc[i],g.loc[j]))
    labels='model first second difference min_control min_model max_control max_model best worst best_round worst_round'
    h=pd.DataFrame(contrasts,columns=labels.split())
    assert f.gap.max()<.00026 and h.best_round.min()>.29
    out.mkdir(parents=True,exist_ok=True)
    h.to_csv(out/'bounds.csv',index=False,float_format='%.12g')
    f.to_csv(out/'tests.csv',index=False,float_format='%.12g')
    print(h[['model','first','second','difference','best','worst','best_round','worst_round']].round(5).to_string(index=False))


if __name__=='__main__':run(*map(Path,sys.argv[1:3]))
