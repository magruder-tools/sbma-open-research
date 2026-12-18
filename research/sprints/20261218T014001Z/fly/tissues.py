"""Post hoc check against FlyAtlas 2 FPKMs 2025, adult female references."""
from geometry import *
from verify import integrity
import gzip,openpyxl
from scipy.spatial import cKDTree
from scipy.stats import spearmanr

def atlas(root):
    p=root/'fatlas.xlsx'
    integrity(p,'ce491c4bf1a839ae91e3427da8065c15623351bb4e7ca17b9f79d0ac5f7a96e0')
    tab=openpyxl.load_workbook(p,read_only=True,data_only=True)['FPKMs 2025']
    it=tab.iter_rows(max_col=35,values_only=True)
    keys=[k.strip()for k in next(it)]
    use=[i for i,k in enumerate(keys)if (k.endswith(' F') and k!='Whole F') or k in ('Ovary','V Sp.','M Sp.')]
    data=[['gene:'+x[0].strip()]+[x[i]for i in use]for x in it if x[0]]
    v=pd.DataFrame(data,columns=['id']+[keys[i].replace(' F','') if keys[i].endswith(' F') else keys[i]for i in use]).set_index('id')
    assert v.index.is_unique
    return v.apply(pd.to_numeric,errors='coerce').dropna()

def lengths(root):
    tx=root/'fgseq.fa.gz'
    integrity(tx,'9ddb50ca3eb4f8612b4402b7328ab3655ebf68164abb4604d6d00f3e127106d4')
    d={}
    with gzip.open(tx,'rt')as f:
        for line in f:
            if line.startswith('>'):
                gene=re.search(r' gene:(\S+)',line)[1]
                n=0
            else:
                n+=len(line.strip())
                d['gene:'+gene]=max(d.get('gene:'+gene,0),n)
    return pd.Series(d)
def run(root,out):
    L=lengths(root)
    aa=atlas(root)
    print(aa.shape,aa.columns.tolist())
    both=read(root)
    y,idx=transform(both['Thorax'])
    use=idx.isin(L.index.intersection(aa.index))
    y=y[use]
    idx=idx[use]
    print('joint',len(idx))
    hz=both['Head']
    hv=np.log2(1e6*hz.loc[idx]/hz.sum()+.5).median(axis=1).values
    a=aa.loc[idx]
    # Match with fixed external lengths and within-experiment Q20+SUMO reference abundance.
    coord=np.column_stack([np.log2(L.loc[idx].values)/.25,y[:,Q+S].mean(axis=1)/.5])
    delta=np.zeros_like(y)
    for g in (W,Q,D,S):
        for j in g:
            delta[:,j]=y[:,j]-np.median(y[:,[i for i in g if i!=j]],axis=1)
    r=delta[:,D[2]]
    print('rank corr, expression difference vs length, head enrichment',spearmanr(r,coord[:,0]).statistic,spearmanr(r,hv-np.median(y,axis=1)).statistic)
    records=[]
    for t in a:
        # Mean of other reference tissues, each with the same weight.
        score=np.log2((a[t]+1)/(a.drop(columns=t).mean(axis=1)+1)).to_numpy()
        available=np.flatnonzero(a[t].values>=5)
        rank=available[np.argsort(-score[available],kind='stable')]
        for top in [50,100,200]:
            ix=rank[:top]
            others=np.setdiff1d(np.arange(len(idx)),ix)
            dist,k=cKDTree(coord[others]).query(coord[ix],k=5)
            ctl=others[k]
            adj=delta[ix]-np.median(delta[ctl],axis=1)
            adjusted=np.median(adj,axis=0)
            good=dist[:,4]<=1
            vals=adj[good,D[2]]
            records.append(dict(tissue=t,top=top,raw=np.median(r[ix]),matched=adjusted[D[2]],
                rank_of_20=1+sum(adjusted<adjusted[D[2]]),lowest_other=min(np.delete(adjusted,D[2])),
                tight_n=good.sum(),tight_median=np.median(vals) if len(vals) else np.nan,
                below0=(adj[:,D[2]]<0).mean(),med_log2_nt=np.median(coord[ix,0])*.25))
    df=pd.DataFrame(records)
    print(df[df.top==100].sort_values('matched').round(3).to_string(index=False))
    df.to_csv(out/'atlas.csv',index=False)
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
