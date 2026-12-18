"""P62d sensitivity. Enumerate every assignment instead of resolving
ambiguous columns on observed outcomes. Report summary ranges only.
"""
from audit import *
from itertools import product
from missing import endpoint


def run(d):
    x=pd.read_csv(d/'raw_proteomics.csv',index_col=0)
    meta=pd.read_csv(d/'metadata_proteomics.csv').set_index('fiberID')
    p=matrix(d,4)
    m=x[x.index.notna()&~x.index.duplicated(False)]
    h=x.columns.str.replace(r'\.\.\.\d+$','',regex=True)
    k=h.isin(meta.index)
    ambiguous=h[k & h.duplicated(False)].unique()
    opts=[np.flatnonzero(h==name) for name in ambiguous]
    fixed=np.flatnonzero(k & ~h.duplicated(False))
    assert len(fixed)==969 and len(opts)==5
    # Supplementary Dataset 4, A1093 and A1127 are date-formatted.
    # Use only the display strings, without assigning biological names.
    assert set(p.index)-set(m.index)=={'numeric_key_1090','numeric_key_1124'}
    disp=p.index.to_series().replace({'numeric_key_1090':'Sep-02','numeric_key_1124':'Sep-07'})
    assert len(m)==2982 and disp.isin(m.index).all()
    retain=m.index.isin(disp)
    assert np.array_equal(h[fixed],x.columns[fixed])
    cover=x.notna().mean().to_numpy()
    print('Raw columns passing >=50% measured, before disambiguation',sum(cover>=.5))
    records=[]
    for take in product(*opts):
        ids=np.r_[fixed,list(take)]
        y=m.iloc[:,ids].copy()
        y.columns=h[ids]
        assert y.shape==(2982,974) and set(y.columns)==set(meta.index)
        good=y.notna().mean(axis=1)
        med=y[good>=.70].median()
        fast=y.loc['MYH1']+y.loc['MYH2']
        z=y.loc['MYH1']/fast
        f=(fast/(fast+y.loc['MYH7'])>=.8)&z.notna()
        obs=np.log2(y/med)
        n=0;dif={}
        for g in ['PLN','ATP2A1']:
            vals=[];worst=[]
            for _,j in meta.loc[y.columns[f]].groupby('subject').groups.items():
                a,b=z[j].to_numpy(),obs.loc[g,j].to_numpy()
                ok=np.isfinite(b)
                if g=='PLN':n+=sum(ok)
                vals.append(spearmanr(a[ok],b[ok]).statistic)
                if g=='PLN':
                    assert len(np.unique(b[ok]))==ok.sum()
                    worst.append(endpoint(a,b,True,False))
            dif[g]=np.mean(vals)
            dif[g+'_positive']=sum(q>0 for q in vals)
            if worst:dif['PLN_worst']=np.mean(worst)
        records.append(dict(n50=sum(cover[ids]>=.5),n30=sum(good>=.30),n70=sum(good>=.70),
            mismatch30=sum((good>=.30)!=retain),mismatch70=sum((good>=.70)!=retain),
            fast=sum(f),withPLN=n,**dif))
    tab=pd.DataFrame(records)
    assert len(tab)==72 and tab.mismatch30.min()==673 and (tab.mismatch70==0).sum()==5
    print('Coverage and rank sensitivity over',len(tab),'possible assignments')
    print('Complete row-set matches at 70%',sum(tab.mismatch70==0),
          'also satisfying 50% in every column',sum((tab.mismatch70==0)&(tab.n50==974)))
    print(tab.agg(['min','max']).T.to_string())


if __name__=='__main__':
    d=Path(sys.argv[1]);check(d,{**FILES,**REPO})
    run(d)
