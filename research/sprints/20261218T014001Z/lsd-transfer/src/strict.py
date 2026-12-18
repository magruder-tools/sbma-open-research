"""X08h. Hold reference columns out of both gene selection and normalization."""
from project_out import *
from sensitivity import score_fit
from scipy.spatial import cKDTree

def expanded(ms,ann,folder,peak,C):
    tr,td,avg=pair(ms['D'],ms['T'])
    st,sd,_=pair(ms['midWT'],ms['midMut'])
    sym=ann.symbol
    u=pd.DataFrame({'symbol':sym[~sym.duplicated(False)&sym.notna()],'treatment':td,'stage':sd,'avg':avg})
    u=u[(u.symbol!='Kdm1a')&u.avg.ge(25)].dropna()
    counts=pd.read_csv(folder/'GSE230546_S22186_read_counts.txt.gz',index_col=0,sep='\t',na_filter=False)
    counts=counts[~counts.index.duplicated(keep=False)]
    u=u[u.symbol.isin(counts.index)]
    u['mean_control']=0.
    h=frame(decorate(u,peak,C),ann,C)
    return h,counts

def matches(v,log_tr,keys,up,dn,k):
    p=up.append(dn)
    rest=v.drop(p)
    names=rest.index
    scaled=(v[keys]-v[keys].mean())/v[keys].std()
    dist,idx=cKDTree(scaled.loc[names]).query(scaled.loc[p],k=list(range(1,k+1)))
    # First k neighbors with replacement between index genes. Each stratum has equal weight.
    a=scaled.loc[p].values
    b=scaled.loc[names].values[idx].mean(1)
    fit=np.linalg.lstsq(np.c_[np.ones(len(rest)),scaled.loc[names].values],log_tr.loc[names].values,rcond=None)[0][1:]
    raw=log_tr.loc[p].values
    neighbor=log_tr.loc[names].values[idx].mean(1)
    bias=(a-b)@fit
    n=len(up)
    def compare(y):return y[:n].mean(0)-y[n:].mean(0)
    def effect(y):return y[3:].mean()-y[:3].mean()
    q=compare(raw);r=compare(neighbor);d=q-r
    corrected=exact(d-compare(bias),3)
    return dict(up=n,down=len(dn),unmatched=effect(q),neighbors=effect(r),adjusted=effect(d),
        adjusted_extreme=exact(d,3)['either_assignments'],bias_estimate=effect(compare(bias)),
        corrected=corrected['mean_log2_difference'],corrected_extreme=corrected['either_assignments'],
        largest_imbalance=max(np.abs((a-b)[:n].mean(0)).max(),np.abs((a-b)[n:].mean(0)).max()),
        distinct_neighbors=len(np.unique(idx)),max_distance=np.max(dist))

def run_strict(g,tr,ms,ann,folder,out,peak,C):
    c=['expression','length','stage','injury_ad_injured','injury_if_injured','day14_DN','ar45_disease']
    h,counts=expanded(ms,ann,folder,peak,C)
    tests=[]; panel=[]; leave=[]
    def check(t,form):
        quiet=t[t.stage.abs()<np.log2(1.3)]
        u,d=select(quiet)
        for i in [2,3,6,7]:
            for k in [1,5,20]:
                panel.append(dict(form=form,features=i,k=k,**matches(quiet,tr,c[:i],u,d,k)))
    check(g.dropna(subset=c),'original_autosomes')
    for j,k in it.product(range(3),range(3,6)):
        train=counts.iloc[:,[i for i in range(6) if i not in (j,k)]]
        target=counts.iloc[:,[j,k]]
        v=h.copy()
        v['mean_control']=v.symbol.map(train.mean(1))
        v['expression']=np.log2(v.mean_control+.5)
        v=v[v.mean_control.ge(25)].dropna(subset=c).copy()
        a=norm(train).loc[v.symbol].values
        b=norm(target).loc[v.symbol].values
        z=a[:,2:].mean(1)-a[:,:2].mean(1)
        ztest=b[:,1]-b[:,0]
        # Rank by magnitude and penalize disagreement between replicates. No held-out values.
        var=.25*((a[:,0]-a[:,1])**2+(a[:,2]-a[:,3])**2)
        v['stat']=z/np.sqrt(.1**2+var)
        form=f'leave_{j+45}_{k+45}'
        f,s=score_fit(v,tr,c,z,ztest)
        tests.append(dict(form=form,**f))
        check(v,form)
    # Within the other five reference columns, fit a direction, then predict the held-out library.
    for j in range(6):
        train=counts.iloc[:,[i for i in range(6) if i!=j]]
        n=3-int(j<3)
        q=norm(train)
        v=h.copy()
        v['mean_control']=v.symbol.map(train.mean(1))
        v=v[v.mean_control.ge(25)].dropna(subset=c).copy()
        a=q.loc[v.symbol].values
        z=a[:,n:].mean(1)-a[:,:n].mean(1)
        var=a[:,:n].var(1,ddof=1)/n+a[:,n:].var(1,ddof=1)/(5-n)
        v['stat']=z/np.sqrt(.1**2+var)
        u,d=select(v)
        # The same per-million scale is calculated for each column individually.
        test=np.log2(1e6*counts/counts.sum()+.5)
        ss=log_panel(test,v.symbol.loc[u],v.symbol.loc[d]).values
        p=np.delete(ss[:3],j).mean() if j<3 else ss[:3].mean()
        r=np.delete(ss[3:],j-3).mean() if j>=3 else ss[3:].mean()
        val=(ss[j]-p)/(r-p)
        leave.append(dict(omitted=j+45,group='C' if j<3 else 'M',genes=len(v),score=val,
           correct=bool((val>.5)==(j>=3)),train_delta=r-p))
    x=pd.DataFrame(tests);y=pd.DataFrame(panel);w=pd.DataFrame(leave)
    for key,df in [('disjoint',x),('neighbors',y),('holdouts',w)]:
        df.to_csv(out/(key+'.csv'),index=False,float_format='%.9g')
    print(x[['form','genes','shift','lo95','hi95','gain','passed_raw_0.25']].round(4).to_string(index=False))
    print(y[y.form.str.startswith('original')|((y.features==7)&(y.k==5))].round(4).to_string(index=False))
    print(w.round(3).to_string(index=False))
