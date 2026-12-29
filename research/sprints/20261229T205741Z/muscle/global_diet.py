"""Mismatched baselines, noisy contrasts and the geometry of all probes.
Usage: python3 global_diet.py <cache> [result-directory]
"""
from arrays import groups
from shared import *
from itertools import combinations,product
import openpyxl,sys

def supp(p,x,group,out):
    book=openpyxl.load_workbook(p,data_only=True,read_only=True)
    b=x.T.groupby(group).mean().T
    d=b.KIN-b.WTN
    u=b.KIH-b.WTN
    h=b.KIH-b.WTH
    rows=[];allids=[]
    for sh in book:
        vals=list(sh.values)
        assert 'AR113Q-NCD/CTR-NCD' in vals[1][10] and 'AR113Q-HFD/CTR-NCD' in vals[1][14]
        v=pd.DataFrame(vals[2:]).dropna(how='all')
        v.index=v[0]
        assert v.index.is_unique and v.index.isin(b.index).all()
        allids.extend(v.index)
        dn=np.abs(d[v.index]-np.log2(v[10].astype(float)))
        du=np.abs(u[v.index]-np.log2(v[14].astype(float)))
        assert max(dn.max(),du.max())<1e-6
        rows.append(dict(sheet=sh.title,n=len(v),max_error_N=dn.max(),max_error_H=du.max(),
            error_if_same_diet=np.abs(h[v.index]-np.log2(v[14].astype(float))).median()))
    assert len(allids)==len(set(allids))
    write(out,'diet_sheet',rows)
    counts=[]
    for name,idx in [('selected',allids),('all',b.index),('other',b.index.difference(allids))]:
        for k,cut in [('closer',1),('half',.5)]:
            a=u.loc[idx].abs()<cut*d.loc[idx].abs()
            t=h.loc[idx].abs()<cut*d.loc[idx].abs()
            counts.append(dict(panel=name,rule=k,n=len(idx),both=(a&t).sum(),common_only=(a&~t).sum(),
                         matched_only=(t&~a).sum(),neither=(~a&~t).sum(),common=a.sum(),matched=t.sum()))
    write(out,'diet_reference',counts)
    return allids

arms=['KIN','WTN','KIH','WTH']
def scenarios(y):
    n=len(y)
    one=np.eye(n)
    b=np.array([y==a for a in arms]).astype(float)
    yield 'obs',b[None,:,:]
    yield 'delete1',b[None,:,:]*(1-one[:,None,:])
    chosen=list(product(*[np.flatnonzero(v) for v in b]))
    yield 'delete4',b[None,:,:]*(1-one[np.array(chosen)])
    a,c,d,f=b
    s1=a+d;s2=c+f
    l1=np.array([one[list(i)].sum(0) for i in combinations(np.flatnonzero(s1),int(a.sum()))])
    l2=np.array([one[list(i)].sum(0) for i in combinations(np.flatnonzero(s2),int(c.sum()))])
    x=np.repeat(l1,len(l2),axis=0)
    z=np.tile(l2,(len(l1),1))
    yield 'perm',np.stack((x,z,s1-x,s2-z),axis=1)

def measure(G,m,noise=True):
    # Compute products of group means, removing self-pairs on diagonal.
    n=m.sum(2)
    r=m/n[:,:,None]
    B=(r @ G) @ r.transpose(0,2,1)
    if noise:
        idx=np.arange(4)
        B[:,idx,idx]=(n*B[:,idx,idx]-r @ G.diagonal())/(n-1)
    def comp(x,y):return np.einsum('i,nij,j->n',x,B,y)
    D=np.array([1,-1,0,0]);H=np.array([0,0,1,-1])
    U=np.array([0,-1,1,0]);C=np.array([0,-1,0,1])
    N2=comp(D,D);H2=comp(H,H);U2=comp(U,U)
    P=comp(D,H)
    # D-H = (N cases - H cases) + (H controls - N controls)
    AC=comp(D,D-U);WT=comp(D,C)
    assert np.allclose(N2-P,AC+WT)
    return dict(normal=N2,high=H2,common=U2,delta=N2-H2,common_delta=N2-U2,
             projection=P,affected=AC,control=WT,along=P/np.where(N2>0,N2,np.nan),
             frac=1-H2/np.where(N2>0,N2,np.nan),gap_change=comp(D-H,D-H))

def run(folder,out):
    files=source(folder,['GSE68441','diet'])
    m,x=table(files,'GSE68441')
    y=groups(m,'GSE68441')
    assert len(x)==25944 and not x.isna().any().any()
    sel=supp(files['401_2016_1550_MOESM4_ESM.xlsx'],x,y,out)
    a=x.to_numpy()
    a=a-a.mean(1,keepdims=True)
    # Limit contribution of high-variance rows to the 90th percentile, pooled across arrays.
    rms=np.sqrt(np.mean(a*a,1))
    cap=np.quantile(rms,.9)
    rows=[];delta=[]
    sets=[('all',a),('cap90',a*np.minimum(1,cap/np.maximum(rms,1e-12))[:,None]),
          ('selected',a[x.index.isin(sel)]),('other',a[~x.index.isin(sel)])]
    for label,z in sets:
        G=z.T @ z/len(z)
        for key,w in scenarios(y.to_numpy()):
            assert (w.sum(2)>=3).all()
            for adj in [True,False] if key=='obs' else [True]:
                result=measure(G,w,adj)
                if key=='obs':
                    # Independently verify direct expression-space distances.
                    v=[z[:,y.eq(q)] for q in arms]
                    for i,j,t in [(0,1,'normal'),(2,3,'high'),(2,1,'common')]:
                        s,r=v[i],v[j]
                        raw=np.mean((s.mean(1)-r.mean(1))**2)
                        correction=s.var(1,ddof=1).mean()/s.shape[1]+r.var(1,ddof=1).mean()/r.shape[1]
                        assert np.isclose(raw-adj*correction,result[t][0],rtol=1e-9,atol=1e-11)
                    rows.append(dict(panel=label,n=len(z),adjusted=adj,**{k:t[0] for k,t in result.items()}))
                    if adj:obs={k:t[0] for k,t in result.items()}
                else:
                    for k,q in result.items():
                        if key=='perm' and k not in {'delta','common_delta','gap_change'}:continue
                        ok=q[np.isfinite(q)]
                        delta.append(dict(panel=label,scenario=key,stat=k,ref=obs[k],n=len(q),usable=len(ok),
                            min=np.min(ok),max=np.max(ok),median=np.median(ok),
                            above0=int(np.sum(ok>0)),ge=int(np.sum(ok>=obs[k]-1e-11)),le=int(np.sum(ok<=obs[k]+1e-11))))
    write(out,'diet_distances',rows)
    write(out,'diet_sensitivity',delta)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable checks')
    run(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else HERE/'results')
