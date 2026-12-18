"""R05. Short proof with rounded-out constants and checks using artificial data."""
from screen import get,comp,sys,np,bound
from itertools import product


def short(path):
    (bl,bh,cl,ch,al,ah,ar),rows,r=get(path)
    _,ha,hb,rp,row=next(z for z in rows if z[0]=='TPM3')
    assert row==1158 and rp<.1592 and r>.7179
    assert ha>.5373 and hb>.4865
    assert .278<bl<bh<.2784 and .3463<cl<ch<.3464
    assert al>.159 and ah<.036 and ar<.023
    assert (.5373**2-.010676)/.989324>.53**2
    # 1. Same orientation. Lower bound ALT change, then limit
    # joint variance change using the ALT-creatinine correlation.
    f=comp
    X=.552
    assert (.159**2-.036**2)/(1-.036**2)>.154**2
    assert f(X)*.3464-.154*X<.278
    z=.123/.279
    assert .023*z+f(.023)*f(z)<.91
    for sl,sh,upper in [(.154,.279,.91),(.279,1.,1.)]:
        m=min(s*x+f(s)*f(x)*.346 for s,x in product([sl,sh],[X,upper]))
        print('minimum at four corners',m)
        assert m>.2784
    # 2. Opposite orientation, allow the common-set correlation of
    # TPM3 with creatinine to be as adverse as its H correlations allow.
    assert f(.53)*f(.3463)-.53*.3463<.612
    s=.8108
    y=.8191
    vals=(s*X-f(s)*f(X)*.3464,s*y-f(s)*f(y)*.53,X*y-f(X)*f(y)*.612)
    print('three contradiction checks',vals)
    assert vals[0]>.2784 and vals[1]<.4865 and vals[2]>.1592
    raw=bound(.7179,X)
    adj=bound(raw,.3464)
    print('lower limits using conservative constants',raw,adj)
    assert raw>.55 and adj>.45
    # Without nesting there is no general sign constraint at this r.
    print('hypothetical equal fractional loss to move +.718 to -.721',
          (.718+.721)/(1+.721))


def synthetic():
    # Purely artificial 16-row samples plus one extra row. Random changes
    # in correlation and effects with both signs, including large changes.
    rng=np.random.default_rng(176383)
    n=50000
    mat=rng.standard_normal((n,17,3))
    mat[:,16,:]*=10**rng.uniform(-1,1.5,(n,1))
    mat=mat @ rng.normal(size=(n,3,3))
    def gram(a):
        b=a-a.mean(axis=1,keepdims=True)
        v=np.linalg.norm(b,axis=1)
        z=b/v[:,None,:]
        return z.transpose(0,2,1) @ z,v
    old,Q=gram(mat[:,:16])
    new,R=gram(mat)
    x=comp(Q/R)
    for j,k in [(0,1),(0,2),(1,2)]:
        prior=old[:,j,k]
        later=new[:,j,k]
        a,b=x[:,j],x[:,k]
        assert np.max(abs(abs(later-prior*comp(a)*comp(b))-a*b))<5e-10
        assert np.all(a*b-comp(a)*comp(b)<=abs(later)+5e-10)
        use=abs(later)>a
        assert np.all(np.sign(later[use])==np.sign(prior[use]))
        assert np.all(prior[use]**2*(1-a[use]**2)>=later[use]**2-a[use]**2-1e-10)
        assert np.all(later**2<=a*a+(1-a*a)*prior**2+1e-10)
    # Projection of any direction with absolute correlation below a
    # positive marginal cannot reverse that marginal.
    for g in [old,new]:
        a,b,r=g[:,0,1],g[:,0,2],g[:,1,2]
        use=(r>abs(a))
        partial=(r-a*b)/comp(a)/comp(b)
        assert (partial[use]>0).all()
        assert (partial[use]**2*(1-a[use]**2)>=r[use]**2-a[use]**2-1e-10).all()
    print(n,'simulated matrices passed')


if __name__=='__main__':
    synthetic()
    short(sys.argv[1])
