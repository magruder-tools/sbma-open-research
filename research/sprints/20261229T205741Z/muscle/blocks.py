"""Respect shared slide barcodes in GSE68441. Descriptive, no matching of animals."""
from shared import *
from arrays import groups
import tarfile,sys,re,openpyxl
from itertools import product
ARMS=['KIN','WTN','KIH','WTH']

def load(folder,out):
    f=source(folder,{'GSE68441','GPL11202','diet'})
    m,x=table(f,'GSE68441')
    g=groups(m,'GSE68441')
    pl=platform(f,'GPL11202')
    rows=[]
    with tarfile.open(f['GSE68441_RAW.tar']) as t:
        for z in t.getmembers():
            name=z.name.split('_')[0]
            with gzip.open(t.extractfile(z),'rt') as r:
                next(r)
                meta=dict(zip(next(r).strip().split('\t'),next(r).strip().split('\t')))
            bc=meta['FeatureExtractor_Barcode']
            slide,sub,unit=bc.split('_')
            assert ('_'+slide+'_S01_') in z.name and ('_'+sub+'_'+unit+'-GPL-') in z.name
            assert slide in meta['FeatureExtractor_ArrayName']
            rows.append(dict(sample=name,arm=g.loc[name],slide=slide,unit=unit,scan=meta['Scan_Date']))
    b=pd.DataFrame(rows).set_index('sample').loc[x.columns]
    assert b.index.is_unique and not b.duplicated(['slide','unit']).any()
    write(out,'diet_blocks',b.rename_axis('sample').reset_index())
    link=b.rename_axis('sample').reset_index().pivot(index='slide',columns='arm',values='sample').loc[:,ARMS]
    assert link.isna().sum().tolist()==[0,0,0,1]
    return x,link,pl.loc[x.index],f

def matched(x,L):
    L=L.dropna()
    return np.stack([x[L[a]].T.to_numpy() for a in ARMS])

def unbi(a,b):
    assert a.shape==b.shape
    n,p=a.shape
    w=a @ b.T / p
    return (w.sum()-np.trace(w))/(n*(n-1))

def distance(x,L,out):
    normal=(x[L.KIN].T.to_numpy()-x[L.WTN].T.to_numpy())
    a,c,b,d=matched(x,L)
    rows=[];train=[]
    y=a-c;z=b-d
    def stats(u,v):
        n=unbi(u,u);h=unbi(v,v)
        return dict(normal=n,high=h,change=n-h,cross=unbi(u,v),shift=unbi(u-v,u-v))
    idx=np.flatnonzero(~L.WTH.isna())
    assert np.allclose(normal[idx],y)
    xprod=normal @ z.T/normal.shape[1]
    p=(xprod.sum()-xprod[idx,np.arange(len(z))].sum())/(len(z)*(len(normal)-1))
    n=unbi(normal,normal);h=unbi(z,z)
    rows.append(dict(set='all',normal=n,high=h,change=n-h,cross=p,shift=n+h-2*p))
    rows.append(dict(set='complete',**stats(y,z)))
    for i,slide in enumerate(L.dropna().index):
        test=np.arange(4)==i
        rows.append(dict(set='omit_'+slide,**stats(y[~test],z[~test])))
        fit=y[~test].mean(0)
        rank=np.argsort(-np.abs(fit),kind='stable')
        for k in (100,836,2000,len(rank)):
            ids=rank[:k]
            w=np.sign(fit[ids])
            train.append(dict(n=k,left_out=slide,train_N=np.mean(y[~test][:,ids] @ w/k),
                            train_H=np.mean(z[~test][:,ids] @ w/k),
                            test_N=(y[i,ids] @ w/k),test_H=(z[i,ids] @ w/k)))
    # All 2^8 flips on complete slides. No assumption of exchangeability across slides.
    s=[]
    for flip in product([0,1],repeat=8):
        f,g=np.array(flip,dtype=bool).reshape(2,4,1)
        u=np.where(f,b,a)-np.where(g,d,c)
        v=np.where(f,a,b)-np.where(g,c,d)
        s.append(stats(u,v))
    r=pd.DataFrame(s)
    assert np.allclose(r.change,-r.change.iloc[::-1].to_numpy())
    for k in ['change','shift']:
        obs=r[k].iloc[0]
        rows[1][k+'_ge']=(r[k]>=obs-1e-12).sum()
        rows[1][k+'_n']=len(r)
    write(out,'diet_block_distances',rows)
    write(out,'diet_holdout',train)

def isoforms(x,L,pl,f,out):
    u=openpyxl.load_workbook(f['401_2016_1550_MOESM5_ESM.xlsx'],read_only=True,data_only=True).active
    b=pd.DataFrame({k:x[L[k].dropna()].mean(1) for k in L})
    d=b.KIN-b.WTN
    h=b.KIH-b.WTH
    r=b.KIH-b.WTN
    rows=[];tags={}
    for line in list(u.values)[1:]:
        for index,side in [(1,'fast'),(5,'slow')]:
            if not line[index]:continue
            sym=line[index]
            fc,ft=line[index+1:index+3]
            ix=pl.index[pl.GENE_SYMBOL.str.upper().eq(sym)]
            j=((d-np.log2(fc)).abs()+(r-np.log2(ft)).abs()).sort_values()
            best=j.index[0]
            ok=j[best]<1e-6 and best in ix
            q=dict(label=sym,side=side,normal=fc,fixed=ft,matching_symbol_probes=len(ix),
                   best_probe=best,score_error=j[best],n_fit=int((j<1e-6).sum()),symbol=pl.loc[best,'GENE_SYMBOL'],match=ok)
            if ok:
                tags[sym]=x.loc[best]
                n,c,t,ct=matched(x.loc[[best]],L)
                dn=n-c;dh=t-ct
                case=x.loc[best,L.KIH].to_numpy()
                ctrl=x.loc[best,L.WTH.dropna()].to_numpy()
                gaps=case[:,None]-ctrl[None,:]
                omit=(case.sum()-case[:,None])/4-(ctrl.sum()-ctrl[None,:])/3
                q.update(matched=2**h[best],control_shift=2**(r[best]-h[best]),case_shift=2**(r[best]-d[best]),
                   retained_log=h[best]/d[best],decrease=abs(h[best])<abs(d[best]),case_greater=(gaps>0).sum(),
                   omit_low=2.**omit.min(),omit_high=2.**omit.max(),
                   complete_n=2.**dn.mean(),complete_h=2.**dh.mean(),complete_positive=(dh>0).sum())
            rows.append(q)
    write(out,'diet_isoforms',rows)
    tags['SLN']=x.loc['A_52_P413395']
    a=pd.DataFrame(tags)
    write(out,'diet_isoform_values',a.rename_axis('sample').reset_index())

def run(folder,out):
    x,l,pl,f=load(folder,out)
    distance(x,l,out)
    isoforms(x,l,pl,f,out)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable checks')
    run(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else HERE/'results')
