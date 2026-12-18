"""R18. Public, aggregate model estimates only. Keep sibling folders in place."""
from pathlib import Path
import re,sys,hashlib
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'platelets'))
from variants import data, A, Z, np, pd, openpyxl, spearmanr, rankdata
TIMES=[4,6,8,10,14,18]
SAME='Pilot_01_02_same'
FIRST='Pilot_01_nums'
SECOND='Pilot_02_nums'
DIGEST={'olinkdelay.xlsx':'0e1e688a0c0851e54caf53baefe547e18ef877823a9b944a60dcf7696256ac58',
        'delay2.xlsx':'d72e4985822e5ff1784c5f44fd7813417508801c0f1952a8211284cd904894f7'}


def save(name,t):
    pd.DataFrame(t).to_csv(HERE/(name+'.csv'),index=False,float_format='%.9g')


def read(d,f,i=0):
    p=Path(d)/f
    assert hashlib.sha256(p.read_bytes()).hexdigest()==DIGEST[f]
    return list(openpyxl.load_workbook(p,data_only=True,read_only=True).worksheets[i].values)


def match(t,u,rule):
    def norm(k):return re.sub('[^A-Z0-9]','',k.upper())
    def labeled(v):
        v=v.copy()
        v['key']=v.name.map(norm) if rule=='norm'else v.name
        return v[~v.key.duplicated(keep=False)]
    return labeled(t).merge(labeled(u).rename(columns={'name':'external'}),on='key',validate='1:1')


def savage(d):
    rows=read(d,'olinkdelay.xlsx')
    a=pd.DataFrame([dict(name=r[0],oid_old=r[1],model=r[2],time=r[4],b=r[5],source=i)for i,r in enumerate(rows[2:],3)])
    assert len(a)==7524 and a.name.nunique()==920 and a.oid_old.nunique()==920
    t=a[['name','oid_old']].drop_duplicates().set_index('name')
    for time in TIMES:
        v=a[a.time==time].pivot(index='name',columns='model',values='b')
        assert len(v)==920 and (v[SAME].isna()==v[FIRST].notna()).all()
        assert (v[FIRST].notna()==v[SECOND].notna()).all() and v[FIRST].count()==334
        t['delay'+str(time)]=v.mean(axis=1)
        t['shared'+str(time)]=v[SAME]
        t['one'+str(time)]=v[FIRST]
        t['two'+str(time)]=v[SECOND]
    return t.reset_index()


def background(d,s):
    t,p=data(d,s)
    t['AZ']=t.oid.isin(p.loc[p.rs.isin([A,Z]),'oid'])
    t['seven']=t.oid.isin(p.loc[p.rs.isin(['rs342293','rs342298']),'oid'])
    t['nonhit']=~(t.Nonly|t.Uonly|t.sig)
    t['qt']=pd.qcut(t.cells,4,labels=False)+1
    return t


def report(t,lab,k,rule,keep=True):
    t=t.dropna(subset=[k])
    d=dict(method=rule,group=lab,term=k,n=len(t))
    if not len(t):return d
    d.update(positive=sum(t[k]>0),median=t[k].median(),both=sum(t.both),reverse=sum(t.opposite&~t.both),larger=sum(t.diffd>0),
        med_n=t.ndelta.median(),med_u=t.udelta.median(),gap=t.diffd.median(),same40=sum(t.rep&~t.opposite),
        disc6=sum(t.rep&t.opposite),AZ=sum(t.AZ))
    if len(t)<8:return d
    a=t.dropna(subset=['cells','base'])
    y=rankdata(a[[k,'diffd','ndelta','udelta','diffz','cells','AZ','seven']].to_numpy(dtype=float),axis=0)
    X=np.c_[np.ones(len(a)),pd.get_dummies(a[['panel','dilution']],drop_first=True,dtype=float)]
    for i,ex in enumerate([None,X,np.c_[X,y[:,5]],np.c_[X,y[:,5:],rankdata(a[['base','K','cv_pct']].to_numpy(),axis=0)]]):
        z=y if ex is None else y-ex @ np.linalg.lstsq(ex,y,rcond=None)[0]
        if i>0:z=z[:,:5]
        if np.linalg.norm(z[:,0])<1e-6:continue
        for j,key in enumerate(['gap','NIH','UCL','z','cells','AZ','seven'],1):
            if j<z.shape[1]and np.std(z[:,j])>1e-9:d[f'rank{i}_{key}']=np.corrcoef(z[:,0],z[:,j])[0,1]
    return d


def tests(t,d):
    tab=savage(d)
    out=[]
    quart=[]
    for rule in ['exact','norm']:
        v=match(t,tab,rule)
        if rule=='exact':
            h=v[v.sig]
            save('joint',h[['name','nih','ucl','oid_old','rep','opposite','cells','AZ','delay4','delay18','shared18','one18','two18']])
        for sub,a in [('all',v),('nonhit',v[v.nonhit]),('noAZ',v[~v.AZ]),('AZ',v[v.AZ]),('noAZ7',v[~(v.AZ|v.seven)]),
                    ('full',v[(v.U==1)&(v.N==1)]),('orig',v[~v.new]),('new',v[v.new])]+[('Q'+str(k),x)for k,x in v.groupby('qt')]:
            for h in TIMES:
                k='delay'+str(h)
                out.append(report(a,sub,k,rule))
                if sub=='all':
                    for tag in ['shared','one','two']:
                        out.append(report(a,sub,tag+str(h),rule))
        for cut in TIMES:
            col='delay'+str(cut)
            for k in [25,50,100]:
                for mode,A0 in [('high',v.nlargest(k,col)),('zero',v.loc[v[col].abs().sort_values().head(k).index]),('low',v.nsmallest(k,col))]:
                    z=report(A0,mode+str(k),col,rule)
                    z['cutoff']=A0[col].min()if mode=='high'else A0[col].max()
                    quart.append(z)
        # The two pilots are available separately for only one data-dependent subset.
        w=v.dropna(subset=['one18','two18'])
        print(rule,len(v),len(w),'pilot rank correlation',spearmanr(w.one18,w.two18).statistic)
    save('time',out)
    save('sets',quart)
    r=pd.DataFrame(out)
    print(r[(r.method=='exact')&r.term.isin(['delay18','shared18','one18','two18'])][
        ['group','term','n','rank0_gap','rank0_NIH','rank0_UCL','rank0_cells','rank3_gap']].round(3).to_string(index=False))


if __name__=='__main__':tests(background(*sys.argv[1:3]),sys.argv[3])
