"""P61g. Bounds for joint superiority from two separate binned distributions per arm.
Only the marginals are estimated. Independent draws across arms, unknown dependence
within arms, unknown order within a bin. See README for the extremal argument.
"""
from margins import *
from scipy.optimize import linprog


def mix(x,y,high):
    # Comonotone for upper and countermonotone for lower.
    if not high:return mix(x,y[::-1],True)[:,::-1]
    a=np.cumsum(x)[:,None]
    b=np.cumsum(y)[None,:]
    p=np.maximum(0,np.minimum(a,b)-np.maximum(a-x[:,None],b-y[None,:]))
    assert np.allclose(p.sum(axis=1),x) and np.allclose(p.sum(axis=0),y)
    return p


def easier(p,high):
    # For a model cell (i,j), sum control mass below both indices.
    c=p.cumsum(axis=0).cumsum(axis=1)
    if high:return c
    return np.pad(c,((1,0),(1,0)))[:-1,:-1]


def program(x,y,val,high):
    # Solve a general transportation problem without imposing a joint form.
    m,n=val.shape
    eq=np.concatenate([np.repeat(np.eye(m),n,axis=1),np.tile(np.eye(n),(1,m))])
    sign=-1 if high else 1
    r=linprog(sign*val.ravel(),A_eq=eq,b_eq=np.r_[x,y],method='highs')
    assert r.success
    return r.fun*sign


def shifted(x,higher,d):
    # Add a sentinel bin beyond each end. Move up to d mass from one tail
    # beyond the opposite end. This dominates every allowed CDF in that direction.
    z=np.r_[0,x,0]
    c=np.clip(z.cumsum()[:-1]+(-d if higher else d),0,1)
    return np.diff(np.r_[0,c,1])


def bound(pairs,high,err=0.,verify=False):
    (u,v),(x,y)=[[shifted(q,high==arm,err) for q in marg]for arm,marg in enumerate(pairs)]
    ctrl=mix(u,v,high)
    case=mix(x,y,high)
    a=easier(ctrl,high)
    b=np.flip(easier(np.flip(case),high))
    z=(case*a).sum()
    assert np.allclose(z,(ctrl*b).sum())
    if verify:
        # One LP per arm holding the other at its proposed extremum.
        assert abs(z-program(x,y,a,high))<1e-8
        assert abs(z-program(u,v,b,high))<1e-8
        # Direct all-cell comparison as a check on strict/inclusive indexing.
        i,j=np.nonzero(case)
        k,l=np.nonzero(ctrl)
        ok=(i[:,None]+int(high)>k[None,:])&(j[:,None]+int(high)>l[None,:])
        assert np.allclose(z,(np.outer(case[i,j],ctrl[k,l])*ok).sum())
    return z


def run_bounds(folder,output):
    files(folder)
    im=original(folder)
    rows=[]
    for j,(n,a) in enumerate(PAIR):
        for th,h in SENS:
            pairs=[(proportions(im,a,z,th,h)[1][::-1],proportions(im,n,z,th,h)[1]) for z in range(2)]
            s,t=[order(b,d)for b,d in zip(*pairs)]
            lo=max(0,s[0]+t[0]-1)
            hi=min(s[2],t[2])
            prev=None
            for delta in [0,.005,.01,.02,.03,.05,.10]:
                lm,um=[bound(pairs,k,delta,delta==0 or (th,h)==SENS[0])for k in (False,True)]
                if prev is None:
                    assert lo-1e-8<=lm<=um<=hi+1e-8
                else:
                    assert lm-1e-8<=prev[0] and um+1e-8>=prev[1]
                prev=(lm,um)
                rows.append([MUSCLES[j//2],MODELS[j%2],n+a,th,h,delta,lm,um,lo,hi])
    x=pd.DataFrame(rows,columns='muscle model panels threshold edge cdf_slack lower upper crude_lo_no_slack crude_hi_no_slack'.split())
    output.mkdir(parents=True,exist_ok=True)
    x.to_csv(output/'paired.csv',index=False,float_format='%.10g')
    print(x[(x.threshold==25)&(x.edge==0)&(x.cdf_slack==0)].round(5).to_string(index=False))
    d=x.groupby(['panels','cdf_slack']).agg({'lower':'min','upper':'max'}).reset_index()
    print(d.round(4).to_string(index=False))


if __name__=='__main__':run_bounds(*map(Path,sys.argv[1:3]))
