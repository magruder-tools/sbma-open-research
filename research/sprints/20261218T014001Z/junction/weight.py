"""P61h,i. What changes if each cross-sectional unit of area gets equal weight?
No conversion to mass, enzyme activity, mitochondrial content or metabolism is assumed.
"""
from concordance import *
from scipy.optimize import brentq


def moments(row,z):
    m=row['mean'+str(z)];s=row['sd'+str(z)]
    return float(m)-err(m),float(m)+err(m),float(s)+err(s)


def cauchy(area,stain,arm):
    a,b,sa=moments(area,arm)
    l,u,sy=moments(stain,arm)
    cov=sa*sy
    return np.array([l-cov/a,u+cov/a,a*l-cov,b*u+cov,a,b])


def grouped(dims,ah,ih,verify=False):
    # ah,ih permit area and intensity to vary within +/- these half-widths.
    # a,y are the aligned printed levels. x,p their probabilities.
    (a,x),(y,p)=dims
    assert a.min()>=ah and y.min()>=ih
    rows=[]
    for high in [False,True]:
        sign=1 if high else -1
        joint=mix(x,p,high)
        def val(t):
            # Choose favorable intensity endpoint everywhere, then area endpoint
            # depending on whether y - t is positive or negative.
            diff=y+sign*ih-t
            return a[:,None]*diff[None,:]+sign*ah*np.abs(diff)[None,:]
        def f(t):
            return np.sum(val(t)*joint)
        v=brentq(f,0,.2,xtol=1.e-13)
        if verify:
            assert abs(program(x,p,val(v),high))<1e-8
            assert abs(program(x,p,val(0),high)-f(0))<1e-7
        rows.append([v,f(0)])
    return np.r_[np.array(rows).T.ravel(),(x @ a)-ah,(x @ a)+ah]


def combine(c,m):
    # Each vector contains low/high area-weighted mean, low/high integrated
    # index, low/high area. Positive index is larger in model.
    u,v,g,h,a,b=c
    r,s,j,k,d,e=m
    return [r-v,s-u,j-h,k-g,j/h if h>0 else np.nan,k/g if g>0 else np.nan,
            k-g+.004*(b-d),(g-k)/(b-d) if b>d else np.nan]


def audit_weight(folder,output):
    files(folder)
    im=original(folder)
    t=tables(folder)
    rows=[]
    for j,(n,a)in enumerate(PAIR):
        labels=[MUSCLES[j//2],MODELS[j%2],n+a]
        b=t[(t.muscle==labels[0])&(t.model==labels[1])&(t.table==2)]
        assert list(b.measure)==['NADH','CSA']
        base=combine(*(cauchy(b.iloc[1],b.iloc[0],z)for z in range(2)))
        rows.append(labels+['summary',0,0,*base])
        for th,h in SENS:
            xy=[(proportions(im,a,z,th,h),proportions(im,n,z,th,h))for z in range(2)]
            for ra,ri,name in [(0,0,'labels'),(.5,0,'area'),(.5,.5,'both')]:
                c,m=[grouped(d,GRID[a][6]*ra,GRID[n][6]*ri,(th,h)==SENS[0])for d in xy]
                rows.append(labels+[name,th,h,*combine(c,m)])
    cols='muscle model panels method threshold edge weighted_lo weighted_hi integrated_lo integrated_hi ratio_lo ratio_hi shifted_upper crossing'
    q=pd.DataFrame(rows,columns=cols.split())
    output.mkdir(parents=True,exist_ok=True)
    q.to_csv(output/'weight.csv',index=False,float_format='%.10g')
    f=q.groupby(['panels','method'],sort=False).agg({k:'min' if k.endswith('lo') or k=='crossing' else 'max' for k in q.columns[6:]})
    print(f.round(6).to_string())


if __name__=='__main__':audit_weight(*map(Path,sys.argv[1:3]))
