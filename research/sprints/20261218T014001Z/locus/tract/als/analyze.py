"""L13c. Aggregate contrasts only. The public inputs remain local to the analyst."""
import sys,hashlib,gzip
from pathlib import Path
import pandas as pd
import numpy as np
from scipy import stats
KEYS='SPINT3 EDDM3B INSL3 KLK3 ART3 MSTN RGMA EDA2R PHOSPHO1 SPINT4 PROK1 EDDM3A ACRV1 TEX101 MSMB ENPP5 OBP2B PSPN MMP3'.split()
IDS={'INSL3':'OID31129','SPINT3':'OID31509','EDDM3B':'OID31365','KLK3':'OID30364','ART3':'OID20346',
     'MSTN':'OID20115','RGMA':'OID21065','EDA2R':'OID21451','ACRV1':'OID30513','TEX101':'OID30971'}


def load(f):
    op=gzip.open if f.endswith('.gz') else open
    with op(f,'rb')as z:assert hashlib.file_digest(z,'md5').hexdigest()=='6753626d76411ab53fd7c7aa2c314390'
    cols=['ML_cohort','SampleID_deidentified','Sex','Age_Collection','possible_outlier','Diagnosis',
        'Plasma_collection_tube_type','Olink_Plate_No','OlinkID','Assay','LOD','NPX','Assay_Warning']
    rows=[]
    for x in pd.read_csv(f,sep='\t',usecols=cols,chunksize=150000,dtype={'ML_cohort':str,'Sex':str}):
        rows.append(x.loc[x.Assay.isin(KEYS)&x.ML_cohort.notna()])
    x=pd.concat(rows,ignore_index=True)
    labels=['ML_cohort','SampleID_deidentified','Sex','Age_Collection','Diagnosis','Plasma_collection_tube_type','Olink_Plate_No']
    meta=x[labels].drop_duplicates().set_index(labels[1])
    assert meta.index.is_unique and meta.ML_cohort.value_counts().to_dict()=={'Training':492,'Testing':122,'External_Set_1':46}
    assert x.possible_outlier.eq('no').all()
    print('assays',x[['Assay','OlinkID']].drop_duplicates().to_dict('records'))
    for k,v in IDS.items():assert set(x[x.Assay==k].OlinkID)=={v}
    keep=[k for k in KEYS if len(x[x.Assay==k])==len(meta)]
    x=x[x.Assay.isin(keep)]
    assert x.NPX.notna().all() and not meta.isna().any().any()
    z=x.pivot(index=labels[1],columns='Assay',values='NPX')[keep]
    lod=x.pivot(index=labels[1],columns='Assay',values='LOD')[keep]
    y=meta.loc[z.index].copy()
    y.columns=['split','sex','age','diagnosis','tube','plate']
    y['case']=(y.diagnosis=='ALS').astype(int)
    assert (y.groupby('plate').tube.nunique()==1).all()
    return y,z,lod


def fit(y,z,adj):
    rhs={'intercept':np.ones(len(y)),'case':y['case'].to_numpy()}
    if 'age'in adj:rhs['age']=(y.age.to_numpy()-60)/10
    if 'quadratic'in adj:rhs['age2']=rhs['age']**2
    if 'sex'in adj:rhs['male']=(y.sex=='Male').astype(float).to_numpy()
    if 'tube'in adj:rhs['heparin']=(y.tube=='HEPARIN').astype(float).to_numpy()
    if 'plate'in adj:
        for i,g in enumerate(sorted(set(y.plate))[1:]):rhs['plate'+str(i)]=(y.plate==g).astype(float).to_numpy()
    if 'interaction'in adj:rhs['interaction']=rhs['case']*rhs['male']
    if 'split'in adj:rhs['test']=(y.split=='Testing').astype(float).to_numpy()
    X=np.column_stack(list(rhs.values()))
    if np.linalg.matrix_rank(X)!=X.shape[1]:return None
    Y=z.loc[y.index].to_numpy()
    A=np.linalg.pinv(X)
    h=np.diag(X @ A)
    if max(h)>.9999999:return None
    point=A @ Y
    u=Y-X @ point
    j=list(rhs).index('interaction') if 'interaction' in adj else 1
    wt=A[j]
    est=point[j]
    infl=u*(wt/(1-h))[:,None]
    se=np.sqrt(np.sum(infl**2,axis=0))
    df=len(y)-X.shape[1]
    b=stats.t.ppf(.975,df)*se
    return pd.DataFrame(dict(beta=est,se=se,p=stats.t.sf(abs(np.divide(est,se,out=np.full_like(est,np.nan),where=se>1e-14)),df)*2,lo=est-b,hi=est+b,
                        df=df,keeps_sign=((est-infl)*est>0).sum(axis=0)),index=z.columns)


def contrast(y,z,lod,out):
    results=[]
    roster=[]
    for label,m in [('Training',y.split=='Training'),('Testing',y.split=='Testing'),
                    ('Pooled',y.split.isin(['Training','Testing'])),('External',y.split=='External_Set_1')]:
        for sex in ['Male','Female','Both']:
            u=y[m&(y.sex.eq(sex)if sex!='Both'else True)]
            for ctrl in ['All','Healthy','Neurological']:
                v=u if ctrl=='All' else u[(u['case']==1)|(u.diagnosis==ctrl+'_control')]
                if len(v)==0 or min(sum(v['case']),sum(1-v['case']))<10:continue
                if label=='External' and ctrl!='All':continue
                for tube in ['All','HEPARIN','EDTA']:
                    w=v if tube=='All'else v[v.tube==tube]
                    if min(sum(w['case']),sum(1-w['case']))<10:continue
                    idx=w.index
                    c=idx[w['case']==1];b=idx[w['case']==0]
                    h=dict(split=label,sex=sex,control=ctrl,tube=tube,cases=len(c),controls=len(b))
                    dif=z.loc[c].mean()-z.loc[b].mean()
                    median=z.loc[c].median()-z.loc[b].median()
                    auc=stats.mannwhitneyu(z.loc[c],z.loc[b],axis=0).statistic/(len(c)*len(b))
                    g=pd.DataFrame(dict(diff=dif,median=median,auc=auc,above_c=(z.loc[c]>lod.loc[c]).sum(),
                        above_b=(z.loc[b]>lod.loc[b]).sum())).assign(**h)
                    roster.append(g)
                    base='age'+('_sex'if sex=='Both'else '')+('_split'if label=='Pooled'else '')
                    specs=['raw',base,base+'_plate',base+'_plate_quadratic']
                    if tube=='All':specs+=[base+'_tube']
                    if sex=='Both':specs+=[base+'_plate_interaction']
                    for spec in specs:
                        r=fit(w,z,spec)
                        if r is not None:results.append(r.assign(**h,model=spec))
    values=pd.concat(results).reset_index()
    raw=pd.concat(roster).reset_index()
    for k,r in [('models',values),('margins',raw)]:r.to_csv(Path(out)/(k+'.csv'),index=False,float_format='%.7g')
    a=values[(values.Assay.isin(KEYS[:3]))&(values.sex=='Male')&(values.tube=='All')&
             (values.model.isin(['age_plate','age_split_plate']))]
    print(a[['Assay','split','control','cases','controls','beta','se','p','lo','hi']].round(3).to_string(index=False))
    print(raw[(raw.sex=='Male')&(raw.control=='All')&(raw.tube=='All')&
           (raw.Assay.isin(KEYS[:3]))].round(3).to_string(index=False))
    return values,raw


if __name__=='__main__':
    f,out=sys.argv[1:]
    y,z,lod=load(f)
    contrast(y,z,lod,out)
