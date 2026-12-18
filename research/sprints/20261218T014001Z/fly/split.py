"""H09b-c. Split biological replicate libraries. Splits overlap and are not subjects."""
from geometry import *

# Average over all ten choices in each of Q20 and Q112. The SUMO group never selects genes.
def groups(y,a):
    ma=y[:,a].mean(1)
    for take in combinations(a,3):
        tr=y[:,take].mean(1)
        yield tr,(5*ma-3*tr)/2
def stats(y,q,d,s,top=200):
    sm=y[:,s].mean(1)
    sums=np.zeros((10,10,8))
    for i,(qt,qv) in enumerate(groups(y,q)):
        for j,(dt,dv) in enumerate(groups(y,d)):
            slope=dt-qt
            ii=np.argpartition(-abs(slope),top-1)[:top]
            a=slope[ii]
            b=dv[ii]-qv[ii]
            c=dv[ii]-sm[ii]
            e=dt[ii]-sm[ii]
            sums[i,j]=[(a*b>0).mean(),(a*c>0).mean(),(a*e>0).mean(),
                np.mean(abs(sm[ii]-qv[ii])<abs(b)),np.mean(abs(sm[ii]-qt[ii])<abs(a)),
                a@b,a@c,a@e]
    r=sums.mean(axis=(0,1))
    keys=['reproduce','reverse_split','reverse_reuse','closer_split_unbalanced','closer_reuse_unbalanced','axis','movement','movement_reuse']
    out=dict(zip(keys,r))
    out['split_min']=sums[:,:,1].min()
    out['split_max']=sums[:,:,1].max()
    out['projected_fraction']=r[6]/r[5] if r[5]>0 else np.nan
    return out

def run(root,out):
    for t,raw in read(root).items():
        res=[]
        for method in ['cpm','mr','clr']:
            y,idx=transform(raw,method)
            for top in [200,50,1000]:
                r=stats(y,Q,D,S,top)
                m=y[:,D].mean(1)-y[:,Q].mean(1)
                n=y[:,D].mean(1)-y[:,S].mean(1)
                z=np.argpartition(-abs(m),top-1)[:top]
                p=(m*n>0)
                r.update(dict(tissue=t,method=method,top=top,full_top=p[z].mean(),full_all=p.mean()))
                if method=='cpm' and top==200:
                    pool=D+S
                    dist=[stats(y,Q,d,sorted(set(pool)-set(d)))for d in combinations(pool,5)]
                    assert len(dist)==252
                    for key in ['reverse_split','movement','reverse_reuse','reproduce']:
                        v=np.array([row[key]for row in dist])
                        r[key+'_upper']=np.mean(v>=r[key]-1e-10)
                        r[key+'_median']=np.median(v)
                    print(t,{k:round(float(v),5)for k,v in r.items()if not isinstance(v,str)},flush=True)
                res.append(r)
        pd.DataFrame(res).to_csv(out/(t+'-split.csv'),index=False)

if __name__=='__main__':run(*map(Path,sys.argv[1:]))
