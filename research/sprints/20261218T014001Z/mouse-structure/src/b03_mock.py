"""B03. Post hoc, same-donor negative controls for both younger proximity and age-matched WT gain."""
from b03_balance import *

def assign_sizes(n,weights):
    # Nearest integer allocation by largest remainders, keeping every arm represented.
    assert n>=3
    target=n*weights
    x=np.maximum(1,np.floor(target).astype(int))
    while x.sum()<n:x[np.argmax(target-x)]+=1
    while x.sum()>n:x[np.argmax(np.where(x>1,x-target,-np.inf))]-=1
    return x

def assignments(b,ratio,rng,reps):
    rows=[];cols=[]
    for donor,ix in enumerate(b):
        size=assign_sizes(len(ix),ratio)
        for rep in range(reps):
            for arm,cells in enumerate(np.split(rng.permutation(ix),size[:2].cumsum())):
                for balance,sel in enumerate((cells,cells[:size.min()])):
                    rows.extend([(((rep*len(b)+donor)*2+balance)*3+arm)]*len(sel))
                    cols.extend(sel)
    return rows,cols

def score(z,metric):
    # Shape: repetitions, donors, equalization level, arms, genes
    def u(v):
        n=v.shape[1]
        total=v.sum(1)
        return ((total*total).sum(-1)-(v*v).sum((1,3)))/(n*(n-1)*v.shape[-1])
    a,b,c=z[:,:,:,0],z[:,:,:,1],z[:,:,:,2]
    if metric=='Y':return u(a-c)-u(a-b)
    if metric=='G':return u(b-c)-u(a-c)
    raise ValueError(metric)

def generate(x,sqrt_x,b,ratio,rng,reps,metric):
    # Four draws per multiply limits memory at the cost of a few additional matrix products.
    out=[]
    for begin in range(0,reps,4):
        k=min(4,reps-begin)
        row,col=assignments(b,ratio,rng,k)
        s=sparse.csr_matrix((np.ones(len(row)),(row,col)),shape=(k*len(b)*6,x.shape[0]))
        shape=(k,len(b),2,3,x.shape[1])
        log=np.log2(1+normalize((s@x).toarray()))
        cell=(s@sqrt_x).toarray()/np.asarray(s.sum(1))
        out.append(np.stack([score(z.reshape(shape),metric) for z in [log,cell]],axis=-1))
    return np.concatenate(out)

def main(a):
    d,genes=readmeta(a);rows=[]
    for i,typ in enumerate(sorted(d.type.unique())):
        if not (a.inputs/'b03'/(typ+'.npz')).exists():continue
        if a.cell and typ!=a.cell:continue
        rng=np.random.default_rng(np.random.SeedSequence([a.seed,i,4]))
        v,x=readtype(a,d,typ)
        ids,g,b=setup(v)
        mask=(x.sum(axis=0).A1>0)
        x=x[:,mask]
        sqrt_x=x.astype(float)
        sqrt_x.data=np.sqrt(sqrt_x.data*np.repeat(1.e6/v.corrected_umi.values,np.diff(sqrt_x.indptr)))
        prefix=dict(cell=typ,complete5=bool(len(ids)==18 and min(map(len,b))>=5),reps=a.reps)
        for metric,arms in [('Y',['52_ASO','26_M','52_M']),('G',['52_ASO','52_M','52_W'])]:
            count=np.array([(v.group==k).sum()/(6 if k=='52_ASO' else 3) for k in arms])
            ratio=count/count.sum()
            mock=[]
            for k in ['52_M','52_W']:
                old=[b[j] for j in np.flatnonzero(g==k)]
                mock.append(generate(x,sqrt_x,old,ratio,rng,a.reps,metric))
            mock=np.mean(mock,axis=0)
            for h,balance in enumerate(['unequal','matched']):
                for j,tr in enumerate(['log_CPM','sqrt_cell']):
                    z=mock[:,h,j]
                    rows.append({**prefix,'metric':metric,'transform':tr,'yield':balance,
                        'median':np.median(z),'mean':np.mean(z),'fraction_positive':(z>0).mean(),
                        'q05':np.quantile(z,.05),'q95':np.quantile(z,.95)})
        print(typ,'complete',flush=True)
    df=pd.DataFrame(rows)
    if a.cell:print(df.to_string(index=False));return
    write(a,'B03_same_donor',df)
    out=[]
    for (metric,tr,balance),r in df.groupby(['metric','transform','yield']):
        for label,q in [('evaluable',r),('complete5',r[r.complete5])]:
            out.append(dict(metric=metric,transform=tr,balance=balance,subset=label,n=len(q),
                 positive_median=int((q['median']>0).sum()),median_of_medians=q['median'].median(),
                 positive_mean=int((q['mean']>0).sum()),median_of_means=q['mean'].median(),
                 positive_95pct=int((q.fraction_positive>=.95).sum()),negative_95pct=int((q.fraction_positive<=.05).sum())))
    write(a,'B03_same_donor_summary',out)
if __name__=='__main__':main(args(options))
