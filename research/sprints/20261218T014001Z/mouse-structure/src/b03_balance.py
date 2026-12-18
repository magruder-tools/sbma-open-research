"""B03. Equal nuclei, equal corrected UMI totals and paired same-donor negative controls.
Subsamples quantify sensitivity to observation depth. They are never new biological replicates.
"""
from b03_core import *
def options(q):
    q.add_argument('--reps',type=int,default=100)
    q.add_argument('--seed',type=int,default=182955)
    q.add_argument('--cell',default='')
def aggregate_rows(x,ix):
    return np.asarray(x[ix].sum(axis=0)).ravel()
def draw_umi(cnt,ng,rng):
    # Hypergeometric sampling without replacement to exactly ng corrected UMI per mouse.
    # Zero genes are skipped for speed.
    a=np.zeros_like(cnt)
    for j,row in enumerate(cnt):
        if row.sum()==ng:a[j]=row
        else:
            yes=row>0
            a[j,yes]=rng.multivariate_hypergeometric(row[yes],int(ng),method='marginals')
    return a
def balanced_score(cnt,mask,nw):
    z=np.log2(1.+normalize(cnt)[:,mask])
    return summary(gram(z),nw)
def paired_y(x,y,o):
    # All three vectors use disjoint cells from the same animals, ordered identically.
    # The off-diagonal cross-products compare different animals only.
    def offdiag(v):
        g=v @ v.T/v.shape[1]
        return (g.sum()-np.trace(g))/(len(v)*(len(v)-1))
    return offdiag(x-o)-offdiag(x-y)
def mock(x,b,cnt,m,mask,ix,rng):
    # Assign old cells to three arms with matched relative nuclei yields.
    # All donors appear in all arms. There is no age or treatment contrast.
    # For the equal version, draw equal nuclei per arm within each donor.
    split=[];matched=[]
    for j in ix:
        n=len(b[j])
        t,y=np.maximum(1,np.round(m[:2]*n).astype(int))
        if t+y>=n:
            t,y=1,1
        r=rng.permutation(b[j])
        if min(t,y,n-t-y)<1:raise ValueError('insufficient retained cells')
        first,second=aggregate_rows(x,r[:t]),aggregate_rows(x,r[t:t+y])
        third=cnt[j]-first-second
        split.extend([first,second,third])
        h=min(t,y,n-t-y)
        matched.extend([first if h==t else aggregate_rows(x,r[:h]),
                        second if h==y else aggregate_rows(x,r[t:t+h]),
                        third if h==n-t-y else aggregate_rows(x,r[t+y:t+y+h])])
    def get(z):
        v=np.log2(1.+normalize(np.vstack(z))[:,mask])
        return paired_y(v[0::3],v[1::3],v[2::3])
    return get(split),get(matched)
def run_type(a,d,typ,rng):
    v,x=readtype(a,d,typ)
    ids,g,b=setup(v);nw=weight(g)
    if not nw:return None
    cnt=aggregate(x,b)
    mask=(cnt>0).any(axis=0);nmin=min(map(len,b));min_umi=int(cnt.sum(axis=1).min())
    old=[np.flatnonzero(g==k) for k in ['52_M','52_W']]
    ratio=np.array([(v.group==k).sum()/n for k,n in [('52_ASO',6),('26_M',3),('52_M',3)]])
    ratio/=ratio.sum()
    eligible=all(len(b[j])>=3 for j in np.concatenate(old))
    prefix=dict(cell=typ,n_mice=len(ids),minimum_nuclei=nmin,minimum_umi=min_umi,
                complete5=bool(len(ids)==18 and nmin>=5),mock_eligible=eligible,reps=a.reps)
    base=balanced_score(cnt,mask,nw)
    for label in ['Y_U','WT_age_U','G_U','Y_pair','projection_U','M52_W52_U']:
        prefix['observed_'+label]=base[label]
    all_rows=[]
    for rep in range(a.reps):
        selected=aggregate(x,[rng.choice(ix,size=nmin,replace=False) for ix in b])
        nuclear=balanced_score(selected,mask,nw)
        umi=balanced_score(draw_umi(cnt,min_umi,rng),mask,nw)
        out={'cell':typ,'rep':rep}
        for method,result in [('cells',nuclear),('umi',umi)]:
            for k in ['Y_U','WT_age_U','G_U','Y_pair','projection_U','M52_W52_U']:
                out[method+'_'+k]=result[k]
        if eligible:
            paired=np.array([mock(x,b,cnt,ratio,mask,ix,rng) for ix in old])
            out['mock_M']=paired[0,0];out['mock_W']=paired[1,0]
            out['mock_unequal'],out['mock_equal']=paired.mean(axis=0)
        all_rows.append(out)
    df=pd.DataFrame(all_rows)
    for k in df:
        if k in ['cell','rep']:continue
        z=df[k].values
        prefix[k+'_median']=np.median(z)
        prefix[k+'_fraction_positive']=np.mean(z>0)
        if k in ['cells_Y_U','umi_Y_U','mock_unequal','mock_equal']:
            prefix[k+'_q05'],prefix[k+'_q95']=np.quantile(z,[.05,.95])
    return prefix
def main(a):
    d,genes=readmeta(a);rows=[]
    p=a.inputs/'b03'/'bal';p.mkdir(exist_ok=True)
    for i,typ in enumerate(sorted(d.type.unique())):
        if a.cell and a.cell!=typ:continue
        rng=np.random.default_rng(np.random.SeedSequence([a.seed,i]))
        f=p/f'{typ}_{a.seed}_{a.reps}.json'
        if f.exists():out=json.loads(f.read_text())
        else:
            out=run_type(a,d,typ,rng)
            if out is not None:
                f.write_text(json.dumps(out,default=lambda v:v.item()))
        if out is None:continue
        rows.append(out)
        print(typ,*[round(out.get(k,np.nan),4) for k in ['observed_Y_U','cells_Y_U_median','umi_Y_U_median',
                                                        'mock_unequal_median','mock_equal_median']],flush=True)
    if a.cell:return
    write(a,'B03_balanced',rows)
    df=pd.DataFrame(rows)
    summary_rows=[]
    for label,w in [('evaluable',df),('complete5',df[df.complete5])]:
        for field in ['observed_Y_U','observed_G_U','cells_Y_U','umi_Y_U','cells_WT_age_U','umi_WT_age_U',
                      'cells_G_U','umi_G_U','cells_Y_pair','umi_Y_pair','cells_projection_U','umi_projection_U',
                      'cells_M52_W52_U','umi_M52_W52_U','mock_unequal','mock_M','mock_W','mock_equal']:
            key=field if field.startswith('observed') else field+'_median'
            q=w[w[key].notna()]
            out=dict(subset=label,effect=field,n=len(q),n_median_positive=int((q[key]>0).sum()),
                     median_of_type_medians=q[key].median())
            if not field.startswith('observed'):
                out['n_positive_95pct_or_more']=int((q[field+'_fraction_positive']>=.95).sum())
            summary_rows.append(out)
    write(a,'B03_balance_summary',summary_rows)
if __name__=='__main__':main(args(options))
