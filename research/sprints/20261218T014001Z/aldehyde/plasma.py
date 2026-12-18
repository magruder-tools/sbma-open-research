"""P57a/d/g. ALS and variability checks, exploratory association screen.
All outputs are aggregate. Run from the sprint repository.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'als_validation'))
from nuisance import *
FOCAL=['ALDH3A1','GALNT5','RBFOX3','CHCHD6','CORO6','NEFL']
SCREEN=['ART3','EDA2R','RGMA','CA3','MYL3','TTN','CSRP3','MYOM3','MEGF10',
        'CKM','NEFL','MB','FABP3','ACTN2','GOT1','GPT','GGT1','ALDOB','ALDH1A1',
        'ALDH2','KRT19','KRT18','KRT5','KRT8','PIP','CA6','AMY1A','MUC7','LPO',
        'AGR2','BPIFA1','SCGB1A1','SFTPD','HBB','PF4','PPBP','NQO1','HMOX1','ANXA1']


def design(y):
    a=pd.concat([(y.age-60)/10,y.sex.eq('Male').astype(int),
        pd.get_dummies(y.plate,drop_first=True,dtype=int)],axis=1)
    x=np.column_stack([np.ones(len(y)),a.loc[:,a.nunique()>1]])
    assert np.linalg.matrix_rank(x)==x.shape[1]
    return x


def cases(y,z,d,out):
    x=np.column_stack([design(y),y.case])
    assert np.linalg.matrix_rank(x)==x.shape[1]
    h=np.linalg.pinv(x)
    hat=np.diag(x @ h)
    scale=np.linalg.norm(h[-1])
    p=z[FOCAL].values
    c=h @ p
    r=p-x @ c
    s=r/np.sqrt(len(y)-x.shape[1])
    a=scale*np.linalg.norm(s,axis=0)
    b=np.linalg.norm(r*(h[-1]/(1-hat))[:,None],axis=0)
    changes=r*(h[-1]/(1-hat))[:,None]
    dl=c[-1]-changes
    q=pd.DataFrame(dict(key=FOCAL,coef=c[-1],ordinary=a,HC3=b,fold=b/a,
          HC3_low=c[-1]-1.96*b,HC3_high=c[-1]+1.96*b,
          deletion_min=dl.min(axis=0),deletion_max=dl.max(axis=0),
          varratio=r[y.case==1].var(axis=0,ddof=1)/r[y.case==0].var(axis=0,ddof=1)))
    for j in [1,0]:
        g=y.case==j
        q['n'+str(j)]=int(g.sum())
        q['above'+str(j)]=(p[g]>d[FOCAL].values[g]).sum(axis=0)
    return q


def correlate(y,z,a,out):
    ans=[]
    q=z.columns.get_loc('ALDH3A1')
    for j,k in [('case',y.case==1),('control',y.case==0),('healthy',y.diagnosis=='Healthy_control'),
           ('edta_cases',(y.case==1)&(y.tube=='EDTA')),
           ('hep_cases',(y.case==1)&(y.tube=='HEPARIN'))]:
        x=design(y[k])
        for label,w in [('linear',z.values[k]),('rank',stats.rankdata(z.values[k],axis=0))]:
            u=w-x @ (np.linalg.pinv(x) @ w)
            u=u/np.linalg.norm(u,axis=0)
            r=np.clip(u[:,q] @ u,-1.,1.)
            r[q]=0.
            rank=stats.rankdata(-abs(r),method='min')
            for pos in np.flatnonzero((rank<=10)|z.columns.isin(SCREEN)):
                if pos==q:continue
                ans.append(dict(group=j,n=len(w),method=label,assay=z.columns[pos],
                   family=a.panel.iloc[pos],rank=int(rank[pos]),r=r[pos],requested=z.columns[pos]in SCREEN))
    s=pd.DataFrame(ans)
    print('Unmeasured among screen',sorted(set(SCREEN)-set(z.columns)))
    print(s[s['rank'].le(5)&(s.group.isin(['case','control']))]
        [['group','method','assay','rank','r']].sort_values(['method','group','rank']).round(3).to_string(index=False))
    s.to_csv(out/'associations.csv',index=False,float_format='%.9g')


def add(y,z,d,out):
    train=y.split=='Training'
    base=pd.concat([y[['age','male','hep']],z[['NEFL']]],axis=1)
    a=z.ALDH3A1
    values=dict(benchmark=None,raw=a,offset=a-d.ALDH3A1,detect=(a>d.ALDH3A1).astype(int),
                floor=np.maximum(a,d.ALDH3A1))
    preds={}
    for k,v in values.items():
        x=base if v is None else pd.concat([base,v],axis=1)
        u=(x-x[train].mean())/x[train].std()
        fit=LogisticRegression(C=1.,tol=1e-10,max_iter=1000).fit(u[train],y.case[train])
        preds[k]=fit.decision_function(u)
    p=pd.DataFrame(preds,index=y.index)
    ev=y.loc[~train]
    runs=[]
    for key,t in [('testing',ev[ev.split=='Testing']),('extra',ev[ev.split!='Testing']),
        ('pooled',ev),('neurological',ev[(ev.hep==0)&ev.diagnosis.ne('Healthy_control')]),
        ('men',ev[ev.male==1])]:
        u,c=au(t,p)
        u['diff']=u.auc-u.auc.iloc[0]
        u['diff_se']=np.sqrt(np.maximum(0,np.diag(c)+c[0,0]-2*c[:,0]))
        u['diff_tube']=u.auc_tube-u.auc_tube.iloc[0]
        u['diff_sexplate']=u.auc_plate_sex-u.auc_plate_sex.iloc[0]
        runs.append(u.reset_index(names='add').assign(split=key))
    s=pd.concat(runs)
    print(s[s['add']=='raw'][['split','auc','diff','diff_se','diff_tube','diff_sexplate']].round(4))
    s.to_csv(out/'gain.csv',index=False,float_format='%.9g')


def main(f,out):
    y,a,z,d,w=readmatrix(f)
    y['male']=y.sex.eq('Male').astype(int)
    y['hep']=y.tube.eq('HEPARIN').astype(int)
    a=a[~a.assay.duplicated(keep=False)]
    z=z[a.index].copy()
    z.columns=a.assay
    d=d[a.index].copy()
    d.columns=a.assay
    assert set(FOCAL)<=set(z.columns)
    print('assays',len(z.columns))
    runs=[]
    groups=[('all',y.case>=0),('heparin',y.hep==1),('edta',y.hep==0),
            ('healthy',y.diagnosis!='Neurological_control'),
            ('neurological',(y.hep==0)&y.diagnosis.ne('Healthy_control')),
            ('training',y.split=='Training'),('testing',y.split=='Testing'),
            ('extra',y.split=='External_Set_1'),('men',y.male==1)]
    for k,j in groups:runs.append(cases(y[j],z[j],d[j],out).assign(group=k))
    u=pd.concat(runs)
    u.to_csv(out/'comparison.csv',index=False,float_format='%.9g')
    print(u[(u.group=='all')|u.key.eq('ALDH3A1')][['group','key','coef','ordinary','HC3','varratio','n1','n0','above1','above0']].round(3).to_string(index=False))
    b=[]
    for k,g in y.groupby('plate'):
        v=z.loc[g.index].ALDH3A1.groupby(g.case)
        b.append(v.mean().diff().iloc[-1])
    print('plate range',min(b),max(b))
    correlate(y,z,a,out)
    add(y,z,d,out)


if __name__=='__main__':main(sys.argv[1],Path(sys.argv[2]))
