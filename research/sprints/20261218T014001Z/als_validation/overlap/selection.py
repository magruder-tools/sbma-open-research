"""P55e. Rank on the ALS Training set only, then compute aggregate shifts.
Never export participants, scores, fitted rules or workbook extracts.
"""
from scores import *
from orderbounds import frontier,limit
from sklearn.metrics import roc_auc_score
LABS=("ALT AST CK Cholesterol Creatinine FFA Free_Testosterone GGT GH "
      "Glucose IGF1 Insulin Testosterone Triglycerides").split()
CLIN=['age','male','hep']


def reader(af,sf):
    y,a,z,lod,warn=readmatrix(af)
    y['hep']=(y.tube=='HEPARIN').astype(int)
    y['male']=(y.sex=='Male').astype(int)
    assert hashlib.sha256(Path(sf).read_bytes()).hexdigest()=='d79e58a2ffc8ff023d63e66ed729ce14a53f61b1be2b957f7f29100878ac7703'
    raw=pd.read_excel(sf,sheet_name='Fig2 B.D+Fig3',header=1)
    sb=[raw[(raw.Study==k)&~raw.Protein.isin(LABS)].set_index('Protein')for k in ['NIH','UCL']]
    a=a[~a.assay.duplicated(keep=False)].set_index('assay',drop=False).assign(oid=a.index[~a.assay.duplicated(keep=False)])
    keys=sorted(set(a.index)&set(sb[0].index)&set(sb[1].index))
    assert len(keys)==2857
    frames=[f.loc[keys].copy()for f in sb]
    v=z[a.loc[keys].oid].copy()
    v.columns=keys
    panel=pd.read_csv(BASE.parent/'als_effects'/'results'/'contrasts.csv')
    p40=set(panel[panel.SBMA40].protein)
    assert len(p40)==40 and p40<=set(keys)
    return y,v,frames,p40


def rank(v,clinical,case,i):
    x=np.column_stack([np.ones(len(i)),clinical[i],case[i]])
    # Remove constant indicators. Frisch-Waugh-Lovell against common controls.
    x=x[:,np.r_[True,np.ptp(x[:,1:],axis=0)>0]]
    assert np.linalg.matrix_rank(x)==x.shape[1]
    value=v[i]
    h=np.linalg.pinv(x)
    coef=h @ value
    residual=value-x @ coef
    sd=np.sqrt(np.sum(residual**2,axis=0)/(len(i)-len(coef)))
    return coef[-1]/(np.linalg.norm(h[-1])*sd)


class Test:
    def __init__(self,y,v,frames,p40):
        self.y=y
        self.keys=np.asarray(v.columns)
        self.nfl=v.columns.get_loc('NEFL')
        self.forty=v.columns.isin(p40)
        self.case=y.case.values
        self.clin=y[CLIN].to_numpy(dtype=float)
        self.val=v.to_numpy(dtype=float)
        self.d=frontier(15)
        self.frames=np.stack([f[['Log2FoldChange','se']].to_numpy()for f in frames])
        self.fitidx=np.flatnonzero(y.split=='Training')
        sets=[y.split=='Testing',y.split=='External_Set_1',
              (y.split!='Training')&(y.hep==0)&y.diagnosis.ne('Healthy_control')]
        self.eval=[np.flatnonzero(a)for a in sets]
        self.seed=np.random.default_rng(551812)

    def order(self,i):
        t=rank(self.val,self.clin,self.case,i)
        assert np.isfinite(t).all()
        order=np.argsort(-abs(t),kind='stable')
        return np.r_[self.nfl,order[order!=self.nfl]]

    def fit(self,i,k):
        p=self.clin[:,np.ptp(self.clin[i],axis=0)>0]
        x=np.column_stack([p,self.val[:,k]])
        a=x[i]
        sd=a.std(axis=0,ddof=1)
        z=(x-a.mean(axis=0))/sd
        f=LogisticRegression(C=1.,max_iter=1500,tol=1e-8).fit(z[i],self.case[i])
        assert f.n_iter_[0]<1500
        h=f.coef_[0,-len(k):]/sd[-len(k):]
        r=dict(n=len(k),overlap=self.forty[k].sum())
        s=f.decision_function(z)
        for name,j in zip(['testing','extra','neuro'],self.eval):
            r[name]=roc_auc_score(self.case[j],s[j])
        for prefix,source in zip(['NIH','UCL'],self.frames):
            c=h*source[k,0]
            a=c.sum()
            b=abs(h) @ source[k,1]
            r[prefix]=a
            r[prefix+'_scaled']=a/(abs(c).sum())
            r[prefix+'_forty']=c[self.forty[k]].sum()
            r[prefix+'_minratio']=a/b
            if prefix=='NIH':
                q=limit(self.d,15,a/b)[1]
                r['oriented_floor']=q if a>0 else 0.
        return r

    def schedule(self,out):
        rows=[]
        train=self.y.split=='Training'
        for tag,w in [('All',train),('Men',train&(self.y.male==1)),('EDTA',train&(self.y.hep==0)),
                      ('Heparin',train&(self.y.hep==1))]:
            i=np.flatnonzero(w)
            k=self.order(i)
            if tag=='All':print('Training only',self.keys[k[:30]])
            for lab,j in [('unrestricted',k),('without40',k[~self.forty[k]]),
                          ('without17',k[~np.isin(self.keys[k],list(set(PANEL)-{'NEFL'}))])]:
                for n in [1,2,5,10,17,30,50,100,200,500,1000,len(j)]:
                    rows.append(dict(group=tag,allow=lab,**self.fit(i,j[:n])))
        a=pd.DataFrame(rows)
        a.to_csv(out/'independent_rank.csv',index=False,float_format='%.9g')
        print(a[(a.group=='All')&(a.allow!='without17')][['allow','n','overlap','testing','extra','neuro','NIH','UCL','NIH_scaled','UCL_scaled','NIH_forty','oriented_floor']].round(3).to_string(index=False))
        print(a[(a.n==17)][['group','allow','overlap','testing','neuro','NIH','UCL']].round(3).to_string(index=False),flush=True)

    def resample(self,out,repeats):
        t=self.y.iloc[self.fitidx]
        groups=[self.fitidx[j]for j in t.groupby(['case','male','hep']).indices.values()]
        rows=[]
        for r in range(repeats):
            i=np.concatenate([self.seed.choice(j,len(j),replace=True)for j in groups])
            k=self.order(i)
            for lab,j in [('unrestricted',k),('without40',k[~self.forty[k]])]:
                for n in [10,17,30,50]:
                    rows.append(dict(allow=lab,**self.fit(i,j[:n])))
        res=pd.DataFrame(rows)
        res['same']=(res.NIH>0)&(res.UCL>0)
        outrows=[]
        for (lab,n),grp in res.groupby(['allow','n']):
            z=dict(allow=lab,n=n,fits=len(grp),both_positive=grp.same.sum())
            for k in ['NIH','UCL','overlap','testing','neuro','NIH_scaled','UCL_scaled']:
                for l,q in zip(['p025','med','p975'],[.025,.5,.975]):
                    z[k+'_'+l]=grp[k].quantile(q)
            outrows.append(z)
        b=pd.DataFrame(outrows)
        b.to_csv(out/'resampled.csv',index=False,float_format='%.9g')
        print(b.iloc[:,:13].round(3).to_string(index=False))


if __name__=='__main__':
    a,s,o=sys.argv[1:4]
    test=Test(*reader(a,s))
    test.schedule(Path(o))
    if len(sys.argv)>4:test.resample(Path(o),int(sys.argv[4]))
