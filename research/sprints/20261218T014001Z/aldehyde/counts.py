"""P57e. Compare count ratios, log differences and published linear RNA results."""
from pathlib import Path
import sys,numpy as np,pandas as pd
import gzip,tarfile,hashlib,re,io
from scipy import stats
TARGET='ENSG00000108602'
WANT={'ALDH3A1','ALDH1A1','ALDH2','ANKRD1','NQO1','GCLM','HMOX1','CHRNG','MYOG','TNNT2','NCAM1','RUNX1','MYH2','MYH1','MYH7','MYMK','PAX7','CKM','TTN'}


def get(folder):
    raw=gzip.open(folder/'GSE215364.txt.gz','rt').read().split('^SAMPLE = ')[1:]
    meta={}
    for s in raw:
        p=dict(re.findall(r'!Sample_characteristics_ch1 = (.*?): (.+)',s))
        meta[s.splitlines()[0].strip()]=dict(arm='ALS' if p['disease state']=='ALS'else 'control',
                male=int(p['Sex']=='M'),age=(int(p['age (years)'])-60)/10.)
    cols=[]
    f=folder/'GSE215364_RAW.tar'
    assert hashlib.sha256(f.read_bytes()).hexdigest()=='bb52f5cd4fe4827af1d31a616dabb2779d0ef895fde80642be065f3d9db41169'
    with tarfile.open(f)as z:
        for h in z:
            if not h.isfile():continue
            g=h.name.split('_')[0]
            assert ('_ALS_' in h.name)==(meta[g]['arm']=='ALS')
            t=pd.read_csv(z.extractfile(h),compression='gzip',sep='\t',index_col=0).iloc[:,0]
            cols.append(t.rename(g))
    x=pd.concat(cols,axis=1)
    md=pd.DataFrame(meta).T.loc[x.columns]
    md['age']=md.age.astype(float)
    md['male']=md.male.astype(int)
    assert np.all(x.values==x.values.astype(int)) and min(md.arm.value_counts())==5
    return x[x.index.str.startswith('ENSG')].astype(int),md


def plain(x,md,out):
    case=md.arm.eq('ALS')
    print('Counts',x.shape,md.groupby('arm').agg({'male':'sum','age':'mean'}),flush=True)
    r=x.loc[TARGET]
    pos=x[(x>0).all(axis=1)]
    l=np.log(pos)
    sf=np.exp(l.sub(l.mean(axis=1),axis=0).median())
    ans=[]
    for key,t in [('raw',r),('cpm',r/x.sum()*1e6),('median_ratio',r/sf)]:
        a,b=t[case].values,t[~case].values
        ratios=[]
        for i in range(len(a)):
            ratios.extend([np.log2(np.delete(a,i).mean()/b.mean()),np.log2(a.mean()/np.delete(b,i).mean())])
        hits=(a[:,None]>b[None,:]).sum()
        result=dict(unit=key,ordered=int(hits),mean_case=a.mean(),mean_control=b.mean(),
                    lg_ratio=np.log2(a.mean()/b.mean()),median_ratio=np.log2(np.median(a)/np.median(b)),
                    leave_min=min(ratios),leave_max=max(ratios),max_share=a.max()/a.sum(),
                    unequal_disp=np.var(a,ddof=1)/np.var(b,ddof=1))
        for q in [0,.01,.1,.5,1]:
            if min(t)+q>0:result['log_'+str(q)]=np.log2(a+q).mean()-np.log2(b+q).mean()
        ans.append(result)
    tab=pd.DataFrame(ans)
    print(tab.round(3).to_string(index=False),flush=True)
    tab.to_csv(out/'counts.csv',index=False,float_format='%.10g')
    return sf


def main(folder,out,which):
    x,md=get(folder)
    sf=plain(x,md,out)
    if which=='plain':return
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats
    import anndata
    f=folder/'aging-14-204450-s002.xlsx'
    assert hashlib.sha256(f.read_bytes()).hexdigest()=='0b3c4a82b496b8abe315c80d58ba88166b649412b753d5e74cb61f02efd10df5'
    ref=pd.read_excel(f,sheet_name='ALS compared to Normal',header=1).set_index('Gene_ID')
    assert ref.loc[TARGET,'Gene_Name']=='ALDH3A1'
    sel=ref.index[ref.Gene_Name.isin(WANT)&~ref.Gene_Name.duplicated(False)]
    for i,design in enumerate(['~arm','~male + age + arm']):
        if which!='both'and int(which)!=i:continue
        dd=DeseqDataSet(counts=x.T,metadata=md,design=design,n_cpus=1,quiet=True)
        dd.deseq2()
        assert np.allclose(dd.obs.size_factors,sf)
        ds=DeseqStats(dd,contrast=['arm','ALS','control'],n_cpus=1,quiet=True)
        ds.summary()
        result=ds.results_df
        u=result.join(ref[['log2FoldChange','baseMean','Gene_Name']],how='inner',rsuffix='_source')
        print(design,len(u),u.log2FoldChange.corr(u.log2FoldChange_source,method='spearman'),
          np.nanmedian(abs(u.baseMean-u.baseMean_source)),flush=True)
        s=u.loc[sel].copy()
        s.to_csv(out/f'model{i}.csv',index=False,float_format='%.9g')
        print(s.loc[TARGET],flush=True)


if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3])
