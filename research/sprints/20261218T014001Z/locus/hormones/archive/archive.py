"""L12h. Summaries only. No sample-level values or identifiers in the outputs."""
from pathlib import Path
import sys,hashlib
import pandas as pd
import numpy as np
from scipy import stats
BASE=Path(__file__).resolve().parent
sys.path.insert(0,str(BASE.parent))
from trial import readtrial
SOURCE='GAHT_pregnancy_metadata_SDRF.tsv'
DATA='Olink_CPA_SPIRO_GAHT_and_pregnancy.npx.csv'
HASH={DATA:'e13ed91fc2a52174749ba1ae0061b31f15f962f2c53fbd71e2e38eb33be39b00',
      SOURCE:'527b6904ba9a4ca23b822324ba9a62d4cd3e7fd8aa7aac6c6b81ae7aebdf6c5e'}
FOCUS='ART3 MSTN RGMA EDA2R PHOSPHO1 INSL3 SPINT3 CST3 SHBG PRL'.split()
ARMS=['CPA','SPIRO']


def panel():
    return list(pd.read_csv(BASE.parent/'crosswalk.csv').protein)


def read(path):
    p=Path(path)
    for f,x in HASH.items():assert hashlib.sha256((p/f).read_bytes()).hexdigest()==x
    s=pd.read_csv(p/SOURCE,sep='\t').set_index('source name')
    d=pd.read_csv(p/DATA,usecols=['SampleID','SampleType','Assay','OlinkID','UniProt','NPX','Count','WellID',
                  'AssayQC','SampleQC','DataAnalysisRefID','ExtNPX','PCNormalizedNPX','PlateID','Group_Name1'])
    assert s.index.is_unique and len(s)==103 and len(d)==123*5420
    d['file']=d.DataAnalysisRefID.factorize()[0]//8
    assert d.DataAnalysisRefID.nunique()==16 and d.PlateID.nunique()==1
    meta=d.groupby('SampleID',sort=False).first()[['SampleType','WellID','file','Group_Name1']]
    assert meta.index[meta.SampleType=='SAMPLE'].symmetric_difference(s.index).empty
    assert d.groupby('SampleID')[['SampleType','WellID','file']].nunique().max().max()==1
    assert not meta.duplicated(['file','WellID']).any()
    assert (s['comment[data file]'].str.contains('23110522')==(meta.loc[s.index,'file']==0)).all()
    meta['arm']=s['characteristics[phenotype]']
    meta['is_subject']=meta.index.isin(s.index)
    assert d[d.SampleID.isin(s.index)].NPX.notna().all()
    assert np.allclose(d.PCNormalizedNPX,d.NPX,equal_nan=True)
    return d,meta


def match(d,a):
    x=d[['OlinkID','Assay','UniProt']].drop_duplicates().set_index('OlinkID')
    assert x.index.is_unique
    x['alias']=x.Assay.str.replace('-','.',regex=False).str.split('_').str[0]
    # Exact matches take priority over aliases. Do not infer identity if a name
    # refers to several Olink IDs. Repeat at a narrower scope for sensitivity.
    exact=x.Assay.isin(a.index)
    x['label']=np.where(exact,x.Assay,x.alias)
    x['exact']=exact
    x=x[x.label.isin(a.index)]
    print('mapping',len(x),x.label.nunique(),'exact',x.loc[exact,'label'].nunique())
    mult=x.label.duplicated(False)
    print('ambiguous',sorted(x.loc[mult,'label'].unique()),'unmatched',sorted(set(a.index)-set(x.label)))
    return x[~mult]


def arms(meta):
    frames={}
    ph=meta.arm.fillna('')
    for arm,f in zip(ARMS,[0,1]):
        rows=meta[ph.str.startswith(arm+'_')&(meta.file==f)].copy()
        stated=np.where(rows.arm.str.endswith('baseline'),0,1)
        rows['visit']=rows.index.to_series().str.split('_').str[1].str[0].map({'0':0,'6':1})
        assert not rows.visit.isna().any()
        assert sum(stated!=rows.visit)==[0,4][f]
        if f:
            assert (rows.Group_Name1.map({'spironolactone_0m':0,'spironolactone_6m':1})==rows.visit).all()
        rows['code']=rows.index.to_series().str.split('_').str[0]
        pair=rows.reset_index().pivot(index='code',columns='visit',values='SampleID')
        assert pair.shape==(20,2) and not pair.isna().any().any()
        frames[arm]=pair
    assert not len(frames['CPA'].index.intersection(frames['SPIRO'].index))
    extra=meta[ph.str.startswith('CPA_')&(meta.file==1)].index
    assert len(extra)==2
    assert all(i.rsplit('_',1)[0] in frames['CPA'].to_numpy().ravel()for i in extra)
    return frames


def matrix(d,x,var='NPX'):
    z=d.pivot(index='SampleID',columns='OlinkID',values=var).loc[:,x.index]
    z.columns=x.label
    return z


def changes(z,pair):
    return pd.DataFrame(z.loc[pair[1]].to_numpy()-z.loc[pair[0]].to_numpy(),columns=z.columns)


def summarize(d,meta,x,a):
    frames=arms(meta)
    z=matrix(d,x)
    vals={}
    for arm,pair in frames.items():
        v=changes(z,pair)
        assert v.notna().all().all()
        vals[arm]=v
        obs=a.loc[z.columns,'estimate_'+arm]
        stated=meta[meta.arm.fillna('').str.startswith(arm+'_')&(meta.file==(arm=='SPIRO'))]
        first=stated.arm.str.endswith('baseline')
        alt=z.loc[stated.index[~first]].mean()-z.loc[stated.index[first]].mean()
        print('SDRF',arm,'cor',alt.corr(obs),'mae',abs(alt-obs).mean(),
               'suffix','mae',abs(v.mean()-obs).mean(),'sign differences',sum(alt*v.mean()<0))
        q=a.loc[z.columns,'adj.p.value_'+arm]
        gap=v.mean()-obs
        print(arm,'n',len(v),'predicted same',sum(abs(gap)<1e-6),
              'gap quantiles',abs(gap).quantile([.1,.5,.95,1]).round(5).to_list(),
              'cor',round(v.mean().corr(obs),5))
        p=stats.ttest_1samp(v,0).pvalue
        r=pd.DataFrame(dict(change=v.mean(),se=v.sem(),median=v.median(),estimate=obs,q=q,
                     paired_p=p,bh=stats.false_discovery_control(p),positive=(v>0).sum()))
        print('disc',sum(r.bh<.05),sum((r.bh<.05)&(r.q<.05)),sum(r.q<.05))
        print(r.loc[[k for k in FOCUS if k in r.index]].round(5).to_string())
    test=stats.ttest_ind(vals['CPA'],vals['SPIRO'],equal_var=False)
    q=stats.false_discovery_control(test.pvalue)
    compare=pd.DataFrame(dict(cpa_minus_spiro=vals['CPA'].mean()-vals['SPIRO'].mean(),p=test.pvalue,q=q))
    print('between',sum(q<.05),sum(q<.1))
    print(compare.nsmallest(8,'q').round(5).to_string())
    print(compare.loc[[k for k in FOCUS if k in compare.index]].round(5).to_string())
    return vals


if __name__=='__main__':
    path,trial=sys.argv[1:3]
    a=readtrial(trial)[1]
    d,meta=read(path)
    x=match(d,a)
    summarize(d,meta,x,a)
