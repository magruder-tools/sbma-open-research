"""Additional X06/07 challenges and arithmetic checks on published mouse data."""
import sys
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.stats import rankdata
from itertools import combinations
from replay import load,exact,assign,save,weekly

def block(x):
    # Already ordered by numeric source identifier. These are possible artificial
    # strata. No evidence that the IDs encode real litters, operators or dates.
    vals=x.to_numpy()
    a=x.index.get_level_values('arm').to_numpy()
    w=assign(17,8)
    def runs(u):
        return (np.diff(u,axis=-1)!=0).sum(axis=-1)+1
    print('ID-order runs',runs(a),'one-sided tail',np.mean(runs(w)<=runs(a)))
    obs=vals[a==1].mean()-vals[a==0].mean()
    rows=[]
    for width in range(2,9):
        for offset in range(width):
            strata=(np.arange(len(a))+offset)//width
            strata=(strata[:,None]==np.unique(strata)).astype(int)
            ok=(w @ strata == a @ strata).all(1)
            cand=w[ok]
            diff=(cand/8-(1-cand)/9) @ vals
            avg=diff.mean()
            rows.append(dict(width=width,offset=offset,n=len(diff),null_mean=avg,observed=obs,centered=obs-avg,
                    P=np.mean(abs(diff-avg)>=abs(obs-avg)-1e-9)))
    return pd.DataFrame(rows)

def broad(tabs):
    """Count all contrasts when choosing the missingness rule and rank scoring.
    Rank either the single animal-level summary (complete weeks) or each weekly
    value before aggregation. Apply one simultaneous two-sided maximum.
    """
    w=assign(17,8)
    v=[];keys=[]
    for endpoint,d in tabs.items():
        for complete in [True,False]:
            x=d.dropna(axis=1) if complete else d
            names=x.columns.to_numpy()
            sub=[]
            for i in range(len(names)):
                for j in range(i,len(names)):
                    g=np.zeros(len(names));g[i:j+1]=1/(j-i+1)
                    sub.append((('level',int(names[i]),int(names[j])),g))
                if i<len(names)-1:
                    g=np.zeros(len(names));g[:i+1]=-1/(i+1);g[i+1:]=1/(len(names)-1-i)
                    sub.append((('change',int(names[i]),int(names[i+1])),g))
            coef=np.array([y for _,y in sub]).T
            for score in ['original','weekly_ranks','animal_ranks']:
                if score=='animal_ranks' and not complete:continue
                y=(x.rank() if score=='weekly_ranks' else x).to_numpy()
                if score=='animal_ranks':
                    m=rankdata(np.round(y @ coef,9),axis=0)
                    b=(w/8-(1-w)/9) @ m
                else:
                    ok=np.isfinite(y).astype(float)
                    y=np.nan_to_num(y)
                    delta=(w @ y)/(w @ ok)-((1-w) @ y)/((1-w) @ ok)
                    b=delta @ coef
                mu=b.mean(0)
                sd=b.std(0)
                z=np.abs((b-mu)/np.where(sd>1e-8,sd,1))
                z[:,sd<=1e-8]=0.
                v.append(z)
                for label,g in sub:
                    keys.append((endpoint,'complete' if complete else 'all',score,*label))
    z=np.hstack(v)
    pk=z.max(axis=1)
    r=pd.DataFrame(keys,columns=['outcome','weeks','score','pattern','a','b'])
    r['Z']=z[0]
    r['P']=np.mean(z>=z[0]-1e-9,axis=0)
    r['P_max_all']=np.mean(pk[:,None]>=z[0]-1e-9,axis=0)
    print('scan count',len(r),'nonconstant',int((z.max(axis=0)>0).sum()))
    return r

def check_ols(tabs):
    # Independent treatment/time/interaction F checks with an explicit design matrix.
    from numpy.linalg import lstsq
    _,am=weekly(tabs)
    def ss(q,y):
        b=lstsq(q,y,rcond=None)[0]
        return ((y-q @ b)**2).sum()
    for i,(name,d) in enumerate(tabs.items()):
        a=np.r_[np.ones(8),-np.ones(9)]
        arm=np.repeat(a,9)[:,None]
        week=np.tile(np.vstack((np.eye(8),-np.ones(8))),(17,1))
        y=d.to_numpy().ravel()
        valid=np.isfinite(y)
        b=np.hstack((np.ones_like(arm),arm,week,arm*week))[valid]
        y=y[valid]
        s=ss(b,y)
        df=len(y)-18
        for key,cols in [('arm',[1]),('time',range(2,10)),('interaction',range(10,18))]:
            f=(ss(np.delete(b,cols,axis=1),y)-s)/len(cols)/(s/df)
            assert abs(f-am.loc[i,key+'_F'])<1e-8
        print(name,'OLS checks passed')
    # Recalculate highlighted randomization tails with integer sums, no matrix products.
    for label,u,factor,numer,denom in [('wire',tabs['wire'][13].dropna(),1,923,11440),
                ('weight9',tabs['weight'][9],100,4,24310),('weight11',tabs['weight'][11],100,10,24310),
                ('rotarod change',rise(tabs['rotarod']),400,25,24310)]:
        a=u.index.get_level_values('arm').to_numpy()
        x=u.to_numpy()*factor
        assert np.max(abs(x-np.rint(x)))<1e-7
        x=np.rint(x).astype(int).tolist()
        k=int(a.sum())
        s=sum(x)
        lhs=abs(len(x)*sum(x[:k])-k*s)
        tails=[abs(len(x)*sum(t)-k*s)>=lhs for t in combinations(x,k)]
        assert len(tails)==denom and sum(tails)==numer
        print(label,'integer check',sum(tails),len(tails))

def rise(d):
    return d.loc[:,9:12].mean(axis=1)-d.loc[:,5:8].mean(axis=1)

def details(tabs):
    r=tabs['rotarod']
    rr=rise(r)
    print('increases T/C',sum(rr.iloc[:8]>0),sum(rr.iloc[8:]>0))
    print('earlier',r.loc[:,5:8].mean(axis=1).groupby(level=0).mean().to_dict())
    print('later',r.loc[:,9:12].mean(axis=1).groupby(level=0).mean().to_dict())
    # Jointly erase any one earlier and any one later session for all animals.
    rows=[]
    for x in range(5,9):
        for y in range(9,13):
            d=rise(r.drop(columns=[x,y]))
            rows.append(dict(early=x,late=y,**exact(d,8)))
    f=pd.DataFrame(rows)
    print('dropping two sessions: differences and nominal tails',
        f[['difference','exact_P']].agg(['min','max']).round(7).to_dict())
    return f

if __name__=='__main__':
    tabs,_=load(sys.argv[1])
    out=Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
    check_ols(tabs)
    save(details(tabs),out/'omit_sessions.csv')
    bl=block(rise(tabs['rotarod']).sort_index(level='mouse'))
    save(bl,out/'blocks.csv')
    print('block range',bl[['n','centered','P']].agg(['min','max']).to_dict())
    b=broad(tabs)
    save(b,out/'broad.csv')
    print(b.sort_values('Z',ascending=False).groupby('outcome').head(1).to_string(index=False))
    print(b[(b.outcome=='rotarod') & (b.pattern=='change') & (b.a==8)].to_string(index=False))
