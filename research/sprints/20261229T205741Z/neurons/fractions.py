"""Audit whether contrast summaries align with each deposited fraction. Never relabel."""
from human import *
from scipy.stats import rankdata
import openpyxl

def run(folder,out):
    src=files(folder,{'GSE142612','paper20'})
    book=openpyxl.load_workbook(src['13041_2020_561_MOESM3_ESM.xlsx'],read_only=True,data_only=True)
    paths=meta(src,'GSE142612')['supplementary_file_1'][0]
    with tarfile.open(src['GSE142612_RAW.tar']) as f:
        cols=[pd.read_csv(f.extractfile(a.rsplit('/',1)[-1]),compression='gzip',sep='\t',keep_default_na=False,
                           index_col=0,dtype={0:str}) for a in paths]
    assert all(t.index.equals(cols[0].index) for t in cols)
    x=pd.concat(cols,axis=1)
    x=x[~x.index.duplicated(False)&~x.index.str.isnumeric()&x.index.to_series().ne('').to_numpy()]
    y=x.to_numpy(float)
    def ids(t):
        assert set(t)<=set(x.index)
        return x.index.get_indexer(t)
    comparisons=[]
    diag=[];mapping=[]
    for which,label in [('Table S1','NT'),('Table S2','HPF')]:
        q=list(book[which].values)
        assert label in q[0][0]
        tab=pd.DataFrame(q[2:],columns=range(7))
        tab.columns=['name','description','logfc','p','adjusted','x','y']
        z=tab[tab.name.isin(x.index)]
        h=y[ids(z.name)]
        published=z.logfc.astype(float).to_numpy()
        for p in [0,1]:
            both=[]
            for i,tag in enumerate(['NT','P4']):
                t=h[:,8*i:8*i+8]
                with np.errstate(divide='ignore',invalid='ignore'):
                    fc=np.log2((p+t[:,:4].mean(1))/(p+t[:,4:].mean(1)))
                both.append(fc)
            for j,b in enumerate(both):
                v=np.isfinite(b)&np.isfinite(published);d=b[v];k=published[v]
                e=np.abs(d-k)
                alt=np.abs(both[1-j][v]-k)
                comparisons.append(dict(table=which,fraction=['NT','P4'][j],offset=p,reported=len(tab),matched=len(z),
                    finite=len(d),signs=int(np.sum(d*k>0)),rho=spearmanr(d,k).statistic,
                    median_abs=np.median(e),q90=np.quantile(e,.9),
                    closer=int(np.sum((e<alt)&np.isfinite(alt))),comparable=np.isfinite(alt).sum()))
            if p==1:
                for i,k in enumerate(z.name):
                    mapping.append(dict(table=which,symbol=k,published=published[i],NT=both[0][i],P4=both[1][i]))
    write(out,'table_alignment',comparisons);write(out,'table_rows',mapping)
    # Restricted matrix of consistently expressed genes.
    z=np.log2(y+1)
    active=(y.min(1)>=10)
    logref=z[active]
    denominators={'none':np.zeros(16),'actin':z[ids(['ACTB'])][0],
            'house':np.median(z[ids(['RPLP0','TBP','PPIA','HPRT1','GUSB'])],axis=0),
            'global':np.median(logref-logref.mean(1,keepdims=True),axis=0),
            'pan':np.median(z[ids(PAN)],axis=0)}
    for name,d in denominators.items():
        delta=(z-d)[:,8:]-(z-d)[:,:8]
        rows={'motor':MN,'pan':PAN,'qPCR3':['MNX1','ISL1','CHAT'],
            'cycling':['MKI67','TOP2A','PCNA','MCM2','CENPF'],
            'matrix':['COL1A1','COL1A2','COL3A1','DCN','LUM'],'glial':['GFAP','S100B','ALDH1L1','AQP4'],
            'early':['SOX2','PAX6','NES','HES1','VIM']}
        rows.update({k:[k] for k in PEP+MN+PAN+['GFAP','AR','ACTB','REST']})
        for key,panel in rows.items():
            xi=ids(panel)
            m1=np.median(delta[xi],axis=0)
            a=np.median((z-d)[xi],axis=0)
            m2=a[8:]-a[:8]
            for metric,v in [('change_first',m1),('marker_first',m2)]:
                if metric=='marker_first' and len(panel)==1:continue
                diag.append(dict(reference=name,marker=key,definition=metric,median=np.median(v),mean=v.mean(),
                    positive=(v>1e-10).sum(),case_mean=v[:4].mean(),control_mean=v[4:].mean(),
                    **dict(zip(GROUPS,v))))
    write(out,'normalization',diag)
    pairs=[]
    for thresh in [1,10,50]:
        keep=y.min(1)>=thresh
        u=z[keep]
        for center in ['global','within_fraction','within_status_fraction']:
            v=u.copy()
            width={'global':16,'within_fraction':8,'within_status_fraction':4}[center]
            for i in range(0,16,width):v[:,i:i+width]-=v[:,i:i+width].mean(1)[:,None]
            R=np.corrcoef(rankdata(v,axis=0).T)[:8,8:]
            for i,g in enumerate(GROUPS):
                q=R[i]
                pairs.append(dict(thresh=thresh,choices=keep.sum(),center=center,source=g,best=GROUPS[np.argmax(q)],
                   same=q[i],highest=q.max(),rank=(q>q[i]).sum()+1,
                   **dict(zip(GROUPS,q))))
    write(out,'fraction_match',pairs)
    extras=[]
    for p in [1,.5,5]:
        z0=np.log2(y+p)
        groups=z0[ids(PEP)].T.reshape(2,8,7)
        _,don,k=next(branches(groups))
        D=np.stack([ranks(t,k) for t in [don[0],don[1],don[1]-don[0]]])
        for method in ['raw','student_scale']:
            A=D.copy()
            if method=='student_scale':
                # Constant scale over allocations, SD of the permutation contrast.
                A/=A.std(axis=1,keepdims=True)
            m=np.abs(A).max(axis=(0,2))
            for s,fraction in enumerate(['NT','P4','paired']):
                for i,gene in enumerate(PEP):
                    extras.append(dict(p=p,method=method,fraction=fraction,gene=gene,stat=A[s,0,i],
                                 max21=int((m>=abs(A[s,0,i])-1e-9).sum()),n=len(m)))
    write(out,'human_multiplicity',extras)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable checks')
    run(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else HERE/'results')
