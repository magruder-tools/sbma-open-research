"""Exact-SNP comparison, then a targeted extension to the published SBMA blood correlations."""
from pathlib import Path
import sys,hashlib,math
import numpy as np
import pandas as pd
from scipy import stats
from sumdata import Oxford,TARGETS,names
import openpyxl
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'assay'/'diagnostics'))
from offsets import build


def setup(sbma,sun):
    d=build(sbma,sun)
    q=openpyxl.load_workbook(sbma,read_only=True,data_only=True)
    for site,df in [('NIH',13),('UCL',14)]:
        cr={r[0]:(i,float(r[3]),float(r[4]),float(r[4])/math.sqrt(float(r[4])**2+df))
            for i,r in enumerate(q['Fig4'].values,1)
            if r[0] in set(d.name) and r[1]==site and r[2]=='Creatinine'}
        assert len(cr)==40
        for j,col in enumerate(['row','cr','ct','cp']):
            d[site[0].lower()+col]=d.name.map({k:v[j] for k,v in cr.items()})
    return d


def sentinel(d,sun):
    s=openpyxl.load_workbook(sun,read_only=True,data_only=True)
    rows=[dict(oid=r[7].split(':')[2],st10=i,rs=r[10],var=r[0],B=r[12],P=r[14])
        for i,r in enumerate(s['ST10'].values,1)if i>=6 and r[0] and r[10] in TARGETS]
    print('ST10 rows',len(rows))
    p=pd.DataFrame(rows).merge(d,on='oid',how='left',validate='m:1')
    for rs,df in p.groupby('rs'):
        ref=df.loc[df.name=='EDA2R','B'].iloc[0]
        assert df['var'].nunique()==1 and ref<0
        df=df[df.name.notna() & (df.name!='EDA2R')].copy()
        df['oriented']=np.sign(ref)*df.B
        print('ST10',rs,len(df),'matched Cr',df.ncr.count())
        print(df[['st10','name','oriented','ndelta','udelta','ncr','ucr']].round(4).to_string(index=False))
        if len(df):
            same=(df.ndelta*df.oriented>0)&(df.udelta*df.oriented>0)
            print('both',same.sum(),len(df))


def profile(cache,d):
    a=Oxford('p',cache)
    ix=a.markers()
    q=d.dropna(subset=['ncr','ucr']).sort_values('name').copy()
    assert len(q)==40
    for rs,(i,info) in ix.items():
        chunk,idx=divmod(i,1048576)
        ch=str(int(a.chr[i])+1)
        out=[]
        for tr in list(q.name.str.lower())+['cst3']:
            m=a.m['traits/qd_ukb_'+tr+'/.zattrs']
            assert m['se']=='unit'
            z=float(a.zscore(tr,chunk)[idx])
            se=float(info['se_unit'])*m['se_scale'][ch]
            beta=z*se
            prob=2*stats.norm.sf(abs(z)*math.sqrt(m['chisq_scale'][ch]))
            out.append((tr,z,beta,prob))
        vectors=pd.DataFrame(out,columns=['target','z','b','p']).set_index('target')
        print('marker',rs,'effect',info['a1'],'other',info['a2'],'EAF',info['eaf'])
        print(vectors.loc[['eda2r','art3','cst3']].to_string())
        scale=np.sign(vectors.loc['eda2r','b'])
        df=q[q.name!='EDA2R'].copy()
        for col in ['z','b','p']:
            df[col]=df.name.str.lower().map(vectors[col])*(scale if col!='p' else 1)
        assert df.b.count()==39
        print('other P<5e-8',df[df.p<5e-8].name.tolist(),'P<.05',df[df.p<.05].name.tolist())
        print('oriented positive',sum(df.b>0),'mean',df.b.mean())
        print('Npos,Upos,both',sum(df.ndelta>0),sum(df.udelta>0),sum((df.ndelta>0)&(df.udelta>0)))
        for label,h in [('all39',df),('noART3',df[df.name!='ART3'])]:
            print(label,'matches both directions',sum((h.b*h.ndelta>0)&(h.b*h.udelta>0)),'of',len(h))
            print('feature: matches, Spearman_B, Spearman_z, Pearson_B')
            for c in ('ndelta','udelta','nt','ut','ncr','ucr','ucp'):
                print(c,sum(h.b*h[c]>0),round(stats.spearmanr(h.b,h[c]).statistic,4),
                      round(stats.spearmanr(h.z,h[c]).statistic,4),round(h.b.corr(h[c]),4))
        print('most extreme oriented effects')
        print(df.loc[df.b.abs().sort_values(ascending=False).index[:6],['name','b','z','ncr','ucr','ucp','ndelta','udelta']].round(4).to_string(index=False))


if __name__=='__main__':
    sbma,sun,cache=sys.argv[1:]
    base=setup(sbma,sun)
    sentinel(base,sun)
    profile(cache,base)
