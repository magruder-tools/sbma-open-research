"""P52g. Leave out entire plate pairs, vary plate labels and vary features.
L2 logistic with Newton steps. No source rows or person-level scores saved.
"""
from tube import *
from scipy.special import expit
from itertools import combinations


def prepared(f):
    a,b,m,l,_=readmatrix(f)
    a=a[(a.split!='External_Set_1')&(a.diagnosis!='Neurological_control')].copy()
    a['male']=a.sex.eq('Male').astype(int)
    a['hep']=a.tube.eq('HEPARIN').astype(int)
    a['pl']=pd.factorize(a.plate,sort=True)[0]
    ph=a.loc[a.hep==1,'pl'].unique()
    assert a.pl.nunique()==9 and len(ph)==5 and (a.groupby('pl').hep.nunique()==1).all()
    v=np.array(m.loc[a.index])
    w=np.array(l.loc[a.index])
    p=b.reset_index(drop=True)
    only=p[p.assay.isin(PANEL)]
    assert len(only)==17
    s=pd.read_csv(BASE.parent/'als_effects'/'results'/'contrasts.csv')
    shared=only.assay.isin(s.loc[s.SBMA40,'protein'])
    groups=[('17',only.index),('16',only.index[only.assay!='NEFL']),
            ('shared',only.index[shared]),('NEFL',only.index[only.assay=='NEFL'])]
    return a,v,w,groups,ph


def design(a,ph):
    h=np.isin(a.pl.values,ph)
    plate=a.pl.values
    age=a.age.values
    male=a.male.values
    case=a.case.values
    out=[]
    for i,j in product(sorted(ph),sorted(set(plate)-set(ph))):
        ix=(plate==i)|(plate==j)
        train=(case==0)&~ix
        # Evaluation plate pairs omitted from the healthy fit for both tests.
        ia,ib=[np.flatnonzero(plate==k)for k in [i,j]]
        ev=[]
        for c in [0,1]:
            x,y=ia[case[ia]==c],ib[case[ib]==c]
            u,v=np.broadcast_arrays(x[:,None],y[None,:])
            q=(male[u]==male[v])&(abs(age[u]-age[v])<=5)
            ev.append((u.ravel(),v.ravel(),q.ravel()))
        out.append((train,h[train].astype(float),ev))
    return out


def rule(a,train,y,report=False):
    x=a[train]
    if x.shape[1]==1:
        v=x.ravel()
        return a.ravel()*np.sign(v[y>0].mean()-v[y==0].mean())
    m=x.mean(axis=0)
    sd=x.std(axis=0,ddof=1)
    sd[sd<1e-10]=1
    z=np.column_stack([(a-m)/sd,np.ones(len(a))])
    x=z[train]
    b=np.zeros(x.shape[1])
    reg=np.eye(x.shape[1])
    reg[-1,-1]=0
    for step in range(50):
        q=expit(x @ b)
        g=x.T @ (q-y)+reg @ b
        if abs(g).max()<2.e-7:break
        H=(x.T*(q*(1-q))) @ x+reg
        delta=np.linalg.solve(H,g)
        b-=delta/max(1.,abs(delta).max()/4)
    else:raise ArithmeticError('fit did not converge')
    if report:
        ref=LogisticRegression(C=1.,max_iter=500,tol=1.e-11).fit(x[:,:-1],y)
        assert np.max(abs(ref.decision_function(z[:,:-1])-z @ b))<5.e-4
    return z @ b


def evaluate(a,d,check=False):
    top=np.zeros(4)
    bot=np.zeros(4)
    for m,y,ev in d:
        s=rule(a,m,y,check)
        # Identical observations can differ at machine precision in matrix products.
        for j,(u,v,q)in enumerate(ev):
            delta=s[u]-s[v]
            wins=(delta>1.e-10)+.5*(abs(delta)<=1.e-10)
            top[2*j]+=wins.sum()
            top[2*j+1]+=wins[q].sum()
            bot[2*j]+=len(u)
            bot[2*j+1]+=q.sum()
    assert min(bot)>0
    return top/bot,bot


def run(f,out):
    a,v,w,groups,ph=prepared(f)
    names=['healthy','healthy_matched','ALS','ALS_matched']
    d=design(a,ph)
    panels={'age_sex':a[['age','male']].values}
    for k,t in [('NPX',v),('LOD',w),('NPX_minus_LOD',v-w)]:
        for size,ix in groups:
            panels[k+'_'+size]=t[:,ix]
    test={}
    for key,z in panels.items():test[key],pairs=evaluate(z,d,True)
    assert pairs[0]==157*57 and pairs[2]==199*32
    print(pairs,flush=True)
    print(pd.DataFrame(test,index=names).T.round(4).to_string(),flush=True)
    dlist=[design(a,t) for t in combinations(range(9),5)]
    res=[]
    for key,z in panels.items():
        results=np.array([evaluate(z,h)[0]for h in dlist])
        for j,r in enumerate(names):
            x=results[:,j]
            res.append(dict(panel=key,comparison=r,pairs=int(pairs[j]),auc=test[key][j],partitions=len(x),
                median=np.median(x),upper95=np.quantile(x,.95),at_least=sum(x>=test[key][j]-1.e-9)))
    s=pd.DataFrame(res)
    print(s[(s.panel.str.contains('17|shared|^NPX_NEFL|age_sex'))&(~s.comparison.str.contains('matched'))].round(4).to_string(index=False),flush=True)
    s.to_csv(out/'permutations.csv',index=False,float_format='%.8g')
    rng=np.random.default_rng(94271)
    trials=1000
    random=[]
    for tag,ix in groups:
        mats=[rng.choice(v.shape[1],len(ix),replace=False) for _ in range(trials)]
        for k,t in [('NPX',v),('LOD',w),('NPX_minus_LOD',v-w)]:
            name=k+'_'+tag
            y=np.array([evaluate(t[:,m],d)[0] for m in mats])
            for j,r in enumerate(names):
                x=y[:,j]
                random.append(dict(panel=name,comparison=r,auc=test[name][j],panels=trials,lower05=np.quantile(x,.05),
                        median=np.median(x),upper95=np.quantile(x,.95),at_least=sum(x>=test[name][j]-1.e-9)))
            print('finished',name,flush=True)
    b=pd.DataFrame(random)
    b.to_csv(out/'random.csv',index=False,float_format='%.8g')
    print(b[b.panel.str.startswith('NPX_')&b.comparison.isin(['healthy','ALS'])].round(4).to_string(index=False))


if __name__=='__main__':run(sys.argv[1],Path(sys.argv[2]))
