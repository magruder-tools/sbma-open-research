"""R14a–d. A preanalytical challenge using assayed targets, no individual records."""
import hashlib,sys
from pathlib import Path
import numpy as np
import pandas as pd
import openpyxl
from scipy.stats import rankdata
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'diagnostics'))
from offsets import build
from handling import stress
SHA=['3ff99d416ee4c2e198a1e60d89f12a62a99a363a0cfaf0466ab7804577746912',
     '114cfc4dd781709deffbaf2770bee2ce1f35de044785b6fe71d1a6012a62a943']


def save(file,obj):
    pd.DataFrame(obj).to_csv(HERE/file,index=False,float_format='%.9g')


def get(sbma,sun,hem,ad,ar):
    a=build(sbma,sun)
    a['selected']=(a.nq<.05)&(a.uq<.05)&(a.N>.5)&(a.U>.5)
    a['same']=a.sign_n==a.sign_u
    assert a.selected.sum()==46 and (a.selected&a.same).sum()==40
    a=a.merge(stress(hem),how='left',on='oid')
    a['rank_h']=a.hem.rank(ascending=False)
    for file,name,digest in zip([ad,ar],['als_d','als_r'],SHA):
        assert hashlib.sha256(Path(file).read_bytes()).hexdigest()==digest
        t=pd.read_table(file)
        t=t[~t.Assay.duplicated(False)]
        a=a.merge(t[['Assay','logFC']].rename(columns={'Assay':'name','logFC':name}),how='left',on='name')
    ref=list(openpyxl.load_workbook(sun,read_only=True,data_only=True)['ST5'].values)
    demo=pd.DataFrame([dict(oid=r[0].split(':')[2],age=r[2],male=r[5],bmi=r[8]) for r in ref[5:] if r[0]])
    assert demo.oid.is_unique
    a=a.merge(demo,how='left',on='oid')
    assert len(a)==2914 and a.hem.count()==1458
    return a


def counts(df,label):
    out=dict(group=label,n=len(df),h_median=df.hem.median(),h_min=df.hem.min(),h_max=df.hem.max(),
             red_cell=sum(df.blood=='Y'),same40=sum(df.same&df.selected),
             opposite6=sum(~df.same&df.selected),np_un=sum((df.ndelta>0)&(df.udelta<0)),
             nn_up=sum((df.ndelta<0)&(df.udelta>0)),
             both_plus=sum((df.ndelta>0)&(df.udelta>0)),both_minus=sum((df.ndelta<0)&(df.udelta<0)))
    for k in ['ndelta','udelta','diffd','diffz','als_d','als_r']:
        v=df[k].dropna()
        out[k+'_n']=len(v)
        out[k+'_positive']=sum(v>0)
        out[k+'_median']=v.median()
    return out


def grade(d,s):
    g=d.dropna(subset=['hem'])
    rows=[counts(g,s)]
    for name,tab in [('high',g.sort_values('hem',ascending=False)),('low',g.sort_values('hem')),
                    ('near_zero',g.sort_values('hem',key=lambda x:x.abs()))]:
        for k in [25,100,200]:
            if len(tab)>k:
                assert tab.iloc[k-1].hem!=tab.iloc[k].hem
                rows.append(counts(tab.head(k),s+'_'+name+'_'+str(k)))
    return rows


def resid(d,cols,rank):
    allcols=cols+['hem','ndelta','udelta','diffd','diffz']
    ar=d.dropna(subset=allcols)
    b=pd.get_dummies(ar[['panel','dilution']],drop_first=True,dtype=float).to_numpy()
    y=ar[allcols].to_numpy(dtype=float)
    if rank:y=rankdata(y,axis=0)
    X=np.c_[np.ones(len(y)),b,y[:,:len(cols)]]
    Y=y[:,len(cols):]
    D=Y-X @ np.linalg.lstsq(X,Y,rcond=None)[0]
    return dict(n=len(D),**dict(zip(allcols[-4:],np.corrcoef(D.T)[0,1:])))


def metrics(t):
    cols=['ndelta','udelta','diffd','diffz','als_d','als_r','age','male','bmi','freeze']
    rows=[]
    for name,d in [('all',t),('exclude46',t[~t.selected]),('RBC',t[t.blood=='Y']),('other',t[t.blood!='Y']),
                 ('full_both',t[(t.N==1)&(t.U==1)]),('both_half',t[(t.N>.5)&(t.U>.5)]),
                 ('both_low',t[(t.N<=.5)&(t.U<=.5)]),('neat',t[t.dilution=='1:1']),
                 ('diluted',t[t.dilution!='1:1']),('drop_100',t[t.rank_h>100]),
                 ('remove_200',t[t.rank_h>200])]+list(t.groupby('panel')):
        for method in ['pearson','spearman']:
            r=d[cols+['hem']].corr(method=method)
            row=dict(group=name,method=method,n=len(d),**r.loc[cols,'hem'].to_dict())
            rows.append(row)
    save('correlations.csv',rows)
    checks=[]
    for name,d in [('all',t),('exclude46',t[~t.selected]),('other',t[t.blood!='Y']),('drop_100',t[t.rank_h>100])]:
        for columns in [[],['freeze'],['freeze','age','male','bmi'],['freeze','age','male','bmi','K','cv_pct']]:
            for rank in [False,True]:
                checks.append(dict(group=name,rank=rank,covariates=' '.join(['panel','dilution']+columns),
                              **resid(d,columns,rank)))
    save('partial.csv',checks)


def tests(a):
    t=a.dropna(subset=['hem'])
    rows=grade(t,'all')+grade(t[~t.selected],'remove46')
    for label,d in t.groupby('panel'):
        rows.extend(grade(d,label))
    for label,mask in [('RBC',t.blood=='Y'),('other',t.blood!='Y')]:
        rows.extend(grade(t[mask],label))
    save('ordering.csv',rows)
    metrics(t)
    for k in ['ndelta','udelta','diffd','als_d','als_r']:
        assert t[k].notna().sum() in [1458,1438]
    disc=a[(a.nq<.05)&(a.uq<.05)&~a.same]
    assert len(disc)==8 and disc.selected.sum()==6
    fields=['name','oid','panel','nih','ucl','selected','ndelta','udelta','hem_row','blood','hem','rank_h']
    save('discordant.csv',disc[fields])
    over=t[t.selected&t.same].copy()
    assert len(over)==13
    over['scale_nih']=abs(over.ndelta/over.hem)
    over['scale_ucl']=abs(over.udelta/over.hem)
    for q in [10,20]:
        over['illustrative_nih_'+str(q)]=over.ndelta-q/100*over.hem
        over['illustrative_ucl_'+str(q)]=over.udelta+q/100*over.hem
    save('same_panel.csv',over[fields+[x for x in over if x.startswith(('scale_','illustrative_'))]])
    print('correlations with hemolysis effect')
    print(t[['hem','ndelta','udelta','diffd','diffz','als_d','als_r','age','male','bmi','freeze']].corr('spearman').hem)
    print('100 highest in exposure comparison',rows[2])


if __name__=='__main__':
    tests(get(*sys.argv[1:6]))
