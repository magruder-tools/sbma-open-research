"""L12b/e. Cross-check the Australian trial's public summary coefficients."""
from pathlib import Path
import sys,hashlib
from collections import Counter
import numpy as np
import openpyxl
import pandas as pd
from scipy import stats
BASE=Path(__file__).resolve().parent
sys.path.insert(0,str(BASE.parent/'profiles'))
from compare import setup
TAU='c9fe8021d297a874de24d0850a653cccae8cfe5984490925471f96599fe0fcd2'
KEY=['ART3','MSTN','RGMA','EDA2R','PHOSPHO1','CST3','SHBG','INSL3','KLK3','FABP3','CA3','TTN']
TRIO=KEY[:3]


def readtrial(path):
    assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==TAU
    w=openpyxl.load_workbook(path,read_only=True,data_only=True)
    out={}
    for i,n in [(1,5279),(2,5279),(3,5279),(4,5278),(5,2711),(7,2922)]:
        s=w.worksheets[i-1]
        r=list(s.values)
        k=5 if i<3 else 4
        df=pd.DataFrame(r[k:],columns=r[k-1])
        assert len(df)==n
        df.insert(0,'au'+str(i),np.arange(k+1,k+1+n))
        assert df.iloc[:,1].is_unique
        out[i]=df.set_index(df.columns[1])
    return out


def check(a,sun):
    checks=[]
    allhits=[]
    for arm in ['CPA','SPIRO']:
        sig=a[1]['adj.p.value_'+arm]<.05
        allhits.append(set(a[1].index[sig]))
        x=a[1].loc[sig,'estimate_'+arm]
        y=a[2].loc[x.index]
        post=arm+'_reach_Estradiol'
        row=dict(arm=arm,n=len(sig),negative=sum(a[1]['estimate_'+arm]<0),sig=sum(sig),
            downward=sum(x<0),same_direction=sum(x*y['estimate_'+post]>0),
            restricted_p05=sum(y['p.value_'+post]<.05),
            restricted_adj05=sum(y['adj.p.value_'+post]<.05),
            restricted_pmax=y['p.value_'+post].max())
        print(row)
        checks.append(row)
    print('overlap',len(allhits[0]&allhits[1]))
    s=openpyxl.load_workbook(sun,read_only=True,data_only=True)
    rows=list(s['ST5'].values)
    u=pd.DataFrame(rows[5:],columns=['id','desc','age','ageSE','ageP','male','sexSE','sexP','bmi','bmiSE','bmiP'])
    u['sun5']=u.index+6
    u=u[u.id.astype(str).str.contains(':OID')].set_index('id')
    print('ST5',len(u),u.index.nunique(),'dup',list(u.index[u.index.duplicated()])[:3])
    f=a[5].copy()
    f['ref']=f.Beta__females=='#REF!'
    f['female']=pd.to_numeric(f.Beta__females,errors='coerce')
    print('reference errors',sum(f.ref),f.loc[f.ref,'Sex_log10_p'].max(),f.loc[~f.ref,'Sex_log10_p'].min())
    f=f.join(u[~u.index.duplicated(keep=False)],on='UKBPPP_ProteinID')
    f['oid']=f.UKBPPP_ProteinID.str.split(':').str[2]
    print('sun match',sum(f.male.notna()),'max sign gap',(f.female+f.male).abs().max())
    print('ref with source',sum(f.ref&f.male.notna()),'no source',sum(f.male.isna()))
    for col,raw in [('Age_Beta','age'),('BMI_Beta','bmi'),('Sex_log10_p','sexP')]:
        print(col,(f[col]-f[raw]).abs().max())
    overlap=f.index.intersection(a[1].index)
    print('trial n exact',len(overlap),'blank effect',pd.to_numeric(f.estimate_CPA,errors='coerce').isna().sum())
    assert set(overlap)==set(f.index[pd.to_numeric(f.estimate_CPA,errors='coerce').notna()])
    assert len(overlap)==2606 and f.male.notna().all() and (f.female+f.male).abs().max()<.0000501
    for arm in ['CPA','SPIRO']:
        for var in ['estimate_','adj.p.value_']:
            diff=(a[1].loc[overlap,var+arm]-f.loc[overlap,var+arm]).abs()
            print(arm,var,diff.count(),diff.max(),sum(diff>1e-8))
    return f,pd.DataFrame(checks)


def select(a,sbma,sun):
    x=setup(sbma,sun).set_index('name')
    f,checks=check(a,sun)
    v=x.join(f[['oid','male','age','bmi','sun5','ref','au5']].rename(columns={'oid':'oid5'}))
    v=v[v.oid5==v.oid].copy()
    v['panel40']=v.ncr.notna()
    v['focus3']=v.index.isin(TRIO)
    v['female']=-v.male
    v['mean_t']=v.total/2
    ct=v[v.panel40]
    print('sex',len(ct),sum(ct.male>0),'sex exceptions',list(ct.index[ct.male<=0]))
    for i in [1,2,3,4,7]:v=v.join(a[i])
    t=v[v.estimate_CPA.notna()].copy()
    print('analysis',len(t),'40=',t.panel40.sum(),'missing',sorted(set(x.index[x.ncr.notna()])-set(t.index)))
    print('negative SBMA',list(t.index[t.panel40&(t.mean_t<0)]))
    print('orientation',t.loc[t.index.intersection(KEY),
       ['oid','au1','au5','sun5','ref','female','ndelta','udelta','estimate_CPA','estimate_SPIRO']].round(4).to_string())
    return t,checks


def ranks(t):
    summaries=[]
    yvars=['estimate_'+v for v in ['CPA','SPIRO','Testosterone','Estradiol','Prolactin','Percent_Fat',
            'Breast_Volume','LN_Testosterone_M','LN_Testosterone_F','LN_Estradiol_M','LN_Estradiol_F']]
    for y in yvars+['female','age','bmi']:
        for group,m in [('matched',t.oid.notna()),('panel40',t.panel40),
                          ('others',~t.panel40),('panel_without_three',t.panel40&~t.focus3),
                          ('panel_without_four',t.panel40&~t.index.isin(KEY[:4]))]:
            for adjust in ['crude','sex','age_sex_bmi','plus_detection']:
                cov={'crude':[],'sex':['female'],'age_sex_bmi':['age','female','bmi'],
                     'plus_detection':['age','female','bmi','N','U','K']}[adjust]
                if y in cov:continue
                q=t.loc[m,[y,'nt','ut','mean_t','ndelta','udelta']+cov].dropna()
                r=q.rank().to_numpy(float)
                X=np.column_stack([np.ones(len(q)),r[:,6:]])
                z=r[:,:6]-X @ np.linalg.lstsq(X,r[:,:6],rcond=None)[0]
                R=np.corrcoef(z.T)[0,1:]
                summaries.append(dict(group=group,variable=y,cov=adjust,n=len(q),
                   match_N=sum(q[y]*q.nt>0),match_U=sum(q[y]*q.ut>0),positive=sum(q[y]>0),
                   **dict(zip(['nt','ut','mean_t','ndelta','udelta'],R))))
    df=pd.DataFrame(summaries)
    print(df[(df.group.isin(['matched','panel40','panel_without_three']))&(df['cov']=='crude')&
        df.variable.isin(yvars[:3]+['female'])].round(3).to_string(index=False))
    return df


def field(t,out):
    c=t[t.panel40]
    rows=[]
    for arm in ['CPA','SPIRO','Testosterone','Estradiol','Prolactin','Percent_Fat','Breast_Volume']:
        x=c['estimate_'+arm]
        hits=c['adj.p.value_'+arm]<.05
        print(arm,x.count(),sum(hits),list(x[hits].round(5).items()))
        pop=t['estimate_'+arm]
        for name in TRIO+['EDA2R','PHOSPHO1']:
            if name not in x:continue
            rows.append(dict(arm=arm,gene=name,rank_low_panel=x.rank()[name],panel_n=x.count(),
                     rank_low_full=pop.rank()[name],full_n=pop.count(),sign_agreement=int(x[name]*c.loc[name,'nt']>0)))
    pd.DataFrame(rows).to_csv(Path(out)/'focal_ranks.csv',index=False)


def main(trial,sbma,sun,out):
    a=readtrial(trial)
    t,checks=select(a,sbma,sun)
    checks.to_csv(Path(out)/'trial_summary.csv',index=False)
    ranks(t).to_csv(Path(out)/'profiles.csv',index=False,float_format='%.8g')
    field(t,out)
    t[t.panel40][['oid','au1','au2','au3','au4','au5','au7','sun5','nih','ucl','ref']].sort_index().to_csv(
        Path(out)/'crosswalk.csv',index_label='protein')


if __name__=='__main__':main(*sys.argv[1:])
