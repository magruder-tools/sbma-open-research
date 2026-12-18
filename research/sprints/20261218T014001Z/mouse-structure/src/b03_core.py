"""B03. Per-animal expression distances, no graph imputation.
Use OMP_NUM_THREADS=1 and OPENBLAS_NUM_THREADS=1 for efficiency.
"""
from common import *
from scipy import sparse
GROUPS=['26_M','26_W','52_M','52_W','52_ASO']
Y,V,M,W,T=range(5)
def readmeta(a):
    p=a.inputs/'b03';d=pd.read_csv(p/'obs.tsv.gz',sep='\t',dtype={'mouse':str,'batch':str})
    return d,np.load(p/'genes.npy')
def readtype(a,d,typ):
    p=a.inputs/'b03'
    fs=sorted(p.glob(typ+'_*.npz'))
    if not fs:raise ValueError('Run b03_prepare.py first.')
    v=d[d.type==typ].copy().reset_index(drop=True)
    x=sparse.vstack([sparse.load_npz(f) for f in fs],format='csr')
    assert np.all(np.asarray(x.sum(axis=1)).ravel()==v.corrected_umi.values)
    return v,x
def setup(v):
    ids=np.sort(v.mouse.unique())
    groups=v.groupby('mouse').group.first().reindex(ids).values
    b=[np.flatnonzero(v.mouse.values==i) for i in ids]
    return ids,groups,b
def weight(g):
    membership=np.asarray([g==k for k in GROUPS],float)
    n=membership.sum(axis=1)
    if n.min()<2:return None
    return n,membership/n[:,None]
def gram(x):
    return (x @ x.T)/x.shape[1]
def geometry(k,nw):
    """K is the gene-normalized Gram matrix of animal expression vectors.
    Pair includes within-group heterogeneity. U subtracts diagonal reuse.
    U distances can be negative. Do not turn them into metric distances by clamping.
    """
    n,w=nw
    dot=w@k @ w.T
    within=w @ np.diag(k)
    naive=np.diag(dot)
    cross=naive+(naive-within)/(n-1)
    def dist(diag):
        return diag[:,None]+diag[None,:]-2*dot
    return dist(within),dist(naive),dist(cross)
def summary(k,nw):
    p,n,u=geometry(k,nw)
    return dict(Y_pair=p[T,M]-p[T,Y],Y_centroid=n[T,M]-n[T,Y],Y_U=u[T,M]-u[T,Y],
        WT_age_pair=p[T,W]-p[T,V],WT_age_U=u[T,W]-u[T,V],
        specificity_U=(u[T,M]-u[T,Y])-(u[T,W]-u[T,V]),
        G_pair=p[M,W]-p[T,W],G_centroid=n[M,W]-n[T,W],G_U=u[M,W]-u[T,W],
        M52_W52_U=u[M,W],T52_W52_U=u[T,W],T52_M52_U=u[T,M],T52_M26_U=u[T,Y],
        M26_W26_U=u[Y,V],T52_W26_U=u[T,V],
        projection_centroid=.5*(n[M,W]+n[M,T]-n[W,T]),
        projection_U=.5*(u[M,W]+u[M,T]-u[W,T]))
def loo(k,g):
    results=[]
    for j in range(len(g)):
        sel=np.arange(len(g))!=j
        nw=weight(g[sel])
        if nw is None:continue
        results.append(summary(k[sel][:,sel],nw))
    ans={'n_loo':len(results)}
    for m in ['Y_U','G_U','M52_W52_U','projection_U']:
        z=[r[m] for r in results]
        if z:ans.update({m+'_loo_min':min(z),m+'_loo_max':max(z)})
    return ans
def normalize(x):
    return x.astype(float)*(1.e6/np.asarray(x.sum(axis=1),dtype=float).reshape(-1,1))
def aggregate(x,b):
    return np.asarray([np.asarray(x[ix].sum(axis=0)).ravel() for ix in b])
def percell_aggregate(x,b):
    vals=[]
    for ix in b:
        z=x[ix].astype(float)
        s=np.asarray(z.sum(axis=1)).ravel()
        z.data=np.sqrt(z.data*np.repeat(1.e6/s,np.diff(z.indptr)))
        vals.append(np.asarray(z.sum(axis=0)).ravel()/len(ix))
    return np.vstack(vals)
def filter_genes(cpm,genes):
    anygene=(cpm>0).any(axis=0)
    half=(cpm>=1).sum(axis=0)>=len(cpm)/2
    technical=np.array([str(k).startswith(('mt-','Rpl','Rps')) for k in genes])
    technical[np.argsort(-cpm.mean(axis=0))[:20]]=True
    return {'detected':anygene,'half':half,'half_exclude_top20_mt_ribo':half&~technical}
def main(a):
    d,genes=readmeta(a)
    p=a.inputs/'b03'
    baseline=[];checks=[]
    for typ in sorted(d.type.unique()):
        v,x=readtype(a,d,typ);ids,g,b=setup(v);nw=weight(g)
        if nw is None:
            print('Fewer than two mice per arm',typ,flush=True);continue
        sizes=np.array(list(map(len,b)))
        cnt=aggregate(x,b);cpm=normalize(cnt);cell=percell_aggregate(x,b)
        masks=filter_genes(cpm,genes)
        prefix=dict(cell=typ,n_animals=len(ids),n_ASO=int((g=='52_ASO').sum()),
                    minimum_nuclei=sizes.min(),complete5=bool(len(ids)==18 and sizes.min()>=5))
        np.savez_compressed(p/(typ+'.npz'),ids=ids.astype(str),groups=g.astype(str),sizes=sizes,
                            counts=cnt,cell=cell.astype('float32'))
        for tr,z in [('log_CPM',np.log2(1+cpm)),('sqrt_cell',cell),('sqrt_CPM',np.sqrt(cpm))]:
            for opt,ix in masks.items():
                k=gram(z[:,ix])
                row={**prefix,'transform':tr,'features':opt,'n_genes':int(ix.sum()),**summary(k,nw),**loo(k,g)}
                checks.append(row)
                if opt=='detected' and tr=='log_CPM':
                    baseline.append(row)
        print(typ,len(ids),'Y_U',baseline[-1]['Y_U'],'G_U',baseline[-1]['G_U'],flush=True)
        del x
    write(a,'B03_geometry',baseline)
    write(a,'B03_transform_sensitivity',checks)
    s=pd.DataFrame(checks)
    counts=[]
    for (tr,f),z in s.groupby(['transform','features']):
        for subset,w in [('evaluable',z),('complete5',z[z.complete5])]:
            out=dict(transform=tr,features=f,subset=subset,n_types=len(w))
            for m in ['Y_pair','Y_centroid','Y_U','WT_age_U','G_pair','G_U','projection_centroid','projection_U','M52_W52_U']:
                out[m+'_positive']=int((w[m]>0).sum())
            out['both_age_positive']=int(((w.Y_U>0)&(w.WT_age_U>0)).sum())
            out['positive_Y_U_all_LOO']=int((w.Y_U_loo_min>0).sum())
            out['positive_G_U_all_LOO']=int((w.G_U_loo_min>0).sum())
            out['positive_D_U_all_LOO']=int((w.M52_W52_U_loo_min>0).sum())
            counts.append(out)
    write(a,'B03_sensitivity_summary',counts)
if __name__=='__main__':main(args())
