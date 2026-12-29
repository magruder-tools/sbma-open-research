"""Stage, endocrine and measurement checks from deposited mouse summary tables."""
from common import *
from pools import PANEL
from itertools import permutations,combinations
import openpyxl
from scipy.stats import spearmanr

def table(f,name):
    with gzip.open(f[name]) as g:enc='utf-16' if g.read(2)==b'\xff\xfe' else 'utf-8'
    v=pd.read_csv(f[name],encoding=enc,sep='\t',keep_default_na=False,dtype=str,index_col=0)
    x=v.apply(pd.to_numeric,errors='coerce')
    return x

def comp(a,b):
    x=np.asarray(a,dtype=float);y=np.asarray(b,dtype=float)
    assert np.isfinite(x).all() and np.isfinite(y).all() and min(x.min(),y.min())>=0
    assert len(x)==len(y)==3
    r=(x.sum()-x[:,None]);q=(y.sum()-y[None,:])
    v=r/np.where(q>0,q,np.nan)
    z=np.r_[x,y];obs=x.mean()-y.mean()
    d=[z[list(c)].mean()-np.delete(z,c).mean() for c in combinations(range(6),3)]
    return dict(case_mean=x.mean(),base_mean=y.mean(),ratio=x.mean()/y.mean() if y.mean()>0 else None,
                median_case=np.median(x),median_base=np.median(y),above=(x[:,None]>y).sum(),
                omit_min=np.nanmin(v) if np.isfinite(v).any() else None,
                omit_max=np.nanmax(v) if np.isfinite(v).any() else None,
                ge=sum(w>=obs-1.e-10 for w in d),le=sum(w<=obs+1.e-10 for w in d),alloc=len(d))

def load(f,out):
    specs=[
      ('GSE261519_WT_vs_AR97Q_vs_ARASO_P7.txt.gz','A_WT A_Q A_ASO'),
      ('GSE261519_WT_vs_AR97Q_13week.txt.gz','L_WT L_Q'),
      ('GSE261519_ARASO_13week.txt.gz','L_ASO'),
      ('GSE261519_ScrambleASO_vs_Rest4ASO_P7.txt.gz','A_scr A_R2'),
      ('GSE286003_WT_vs_AR97Q_vs_testosterone.txt.gz','B_WT B_Q B_T'),
      ('GSE286003_AR-24Q.txt.gz','B_24'),
      ('GSE286003_Scramble_vs_Rest_ASO3.txt.gz','B_scr B_R3')]
    entries={};manifest=[];rows=[]
    for file,groups in specs:
        x=table(f,file)
        dup=x.index.duplicated(False)
        assert x.shape==(45777,3*len(groups.split()))
        v=x[~dup]
        for n,key in enumerate(groups.split()):
            y=v.iloc[:,3*n:3*n+3]
            entries[key]=y
            for col in y:
                r=y[col]
                manifest.append(dict(file=file,arm=key,column=col,rows=len(x),duplicates=dup.sum(),missing=x[col].isna().sum(),
                                     total=x[col].sum(),positive=(x[col]>0).sum()))
            for name in PANEL+['B2m']:
                if name in y.index:rows.append(dict(arm=key,gene=name,**dict(zip(['a','b','c'],y.loc[name].tolist()))))
    write(out,'bulk_samples',rows);write(out,'bulk_map',manifest)
    comps=[]
    for a,b in [('A_Q','A_WT'),('B_Q','B_WT'),('B_24','B_WT'),('B_Q','B_24'),('B_T','B_Q'),
                ('A_ASO','A_Q'),('L_Q','L_WT'),('L_ASO','L_Q'),('L_ASO','L_WT'),('A_R2','A_scr'),('B_R3','B_scr')]:
        for gene in PANEL:
            if not all(gene in entries[k].index for k in [a,b]):continue
            x,y=[entries[k].loc[gene].to_numpy(float) for k in [a,b]]
            if np.isfinite(x).all() and np.isfinite(y).all():
                comps.append(dict(case=a,base=b,gene=gene,**comp(x,y)))
    write(out,'bulk_comparisons',comps)
    refs=[]
    for gene in ['Uts2','Uts2b','Calca','Calcb','Vip','Ucn']:
        for base in ['B2m','Chat','Slc5a7','Syp','Snap25']:
            for u,v in [('L_Q','L_WT'),('L_ASO','L_Q'),('L_ASO','L_WT'),('B_T','B_Q')]:
                a,b=[entries[k].loc[gene].values/entries[k].loc[base].values for k in (u,v)]
                refs.append(dict(gene=gene,denominator=base,case=u,base=v,**comp(a,b)))
    write(out,'bulk_ratios',refs)
    overlaps=[]
    for u,v in [('A_WT','B_WT'),('A_Q','B_Q'),('A_scr','B_scr'),('L_Q','L_ASO')]:
        a,b=entries[u],entries[v]
        common=a.index.intersection(b.index)
        x=a.loc[common];y=b.loc[common]
        for i in x:
            for j in y:
                xa=x[i].to_numpy();yb=y[j].to_numpy()
                ok=np.isfinite(xa)&np.isfinite(yb)&(np.minimum(xa,yb)>0)
                q=np.log2(xa[ok]/yb[ok])
                overlaps.append(dict(left=u,right=v,a=i,b=j,positive=len(q),exact=(q==0).sum(),
                    rho=spearmanr(xa[ok],yb[ok]).statistic,median_abs=np.median(abs(q)),p90=np.quantile(abs(q),.9)))
    write(out,'bulk_overlap',overlaps)
    return entries

def workbook(f,d,out):
    book=openpyxl.load_workbook(f['41467_2026_70244_MOESM4_ESM.xlsx'],read_only=True,data_only=True)
    a=list(book['Fig. 8'].values);b=list(book['Suppl. Fig. 16'].values)
    assert a[4][6:11]==('WT','AR-24Q','AR-97Q onset','AR-97Q early','AR-97Q advanced')
    assert 'B2m' in a[1][12] and a[4][12]=='P7' and 'RNA-seq' in b[1][0]
    checks=[];ratios=[];scores=[]
    for i in [13,16,19]:
        g=a[4][i]
        assert g==a[12][i]
        xx=np.array([r[i] for r in a[5:11]],float)
        zz=np.r_[d['A_WT'].loc[g],d['A_Q'].loc[g]].astype(float)
        checks.append(dict(panel='8d',gene=g,method='TPM',n=len(xx),max_error=max(abs(xx-zz)),
                   sorted_error=max(abs(np.sort(xx)-np.sort(zz)))))
        assert max(abs(xx[:3]-zz[:3]))<1e-4  # verify the WT mapping separately
        z=np.array([r[i] for r in a[13:22]],float)
        for c,r,u,v in [('97Q','WT',z[3:6],z[:3]),('AR_ASO','97Q',z[6:],z[3:6]),('AR_ASO','WT',z[6:],z[:3])]:
            ratios.append(dict(panel='8e',gene=g,case=c,base=r,**comp(u,v)))
    for i in [9,12]:
        g=b[4][i]
        z=np.array([r[i] for r in b[5:11]],float)
        ratios.append(dict(panel='S16b',gene=g,case='Rest4_2',base='scramble',**comp(z[3:],z[:3])))
    for i in range(5,12):
        g=b[i][0]
        assert g==a[i][5]
        y=np.array(b[i][1:7],float)
        z=np.r_[d['L_WT'].loc[g],d['L_Q'].loc[g]].astype(float)
        for offset in [0,1]:
            v=np.log2((z+offset)/(z[:3].mean()+offset))
            checks.append(dict(panel='S16a',gene=g,method='log2plus'+str(offset),n=len(v),max_error=max(abs(y-v)),
                          sorted_error=max(abs(np.sort(y)-np.sort(v)))))
        scores.append(dict(gene=g,**dict(zip(['wt','Q24','Q97P','Q97E','Q97A'],a[i][6:11]))))
    write(out,'workbook_check',checks);write(out,'workbook_qpcr',ratios);write(out,'workbook_array',scores)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable checks')
    folder=Path(sys.argv[1]);out=Path(sys.argv[2]) if len(sys.argv)>2 else HERE/'results'
    f=files(folder,{'published261519','published286003','paper'})
    d=load(f,out)
    workbook(f,d,out)
