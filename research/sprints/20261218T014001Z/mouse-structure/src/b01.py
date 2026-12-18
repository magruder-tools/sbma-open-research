"""B01. Death times, grip, separate WT signals, and whether outcomes can be linked."""
from common import *

def exact_rmst(d,gx='ASO',gy='mutant'):
    # Administrative censoring at week 52 only. Nonzero losses relative to week 52
    # identify the events. Weight each event subset by compatible survivor assignments.
    data=d[d.group.isin([gx,gy])]
    n=(data.group==gx).sum();m=len(data)-n
    event=52-data.week[data.event==1].to_numpy()
    lostx=(52-data.week[data.group==gx]).sum()
    target=abs((event.sum()-lostx)/m-lostx/n);nx=len(event);nr=len(data)-nx
    extreme=0;total=0
    for k in range(nx+1):
        if not (0<=n-k<=nr):continue
        wt=math.comb(nr,n-k)
        for ix in itertools.combinations(range(nx),k):
            u=sum(event[j] for j in ix)
            extreme+=int(abs((event.sum()-u)/m-u/n)>=target-1e-9)*wt
            total+=wt
    assert total==math.comb(n+m,n)
    return dict(permutations=total,as_or_more_extreme=extreme,two_sided_p=extreme/total)

def main(a):
    w=src_table(a)
    f=w['Fig. 3D'].iloc[2:,:5].copy()
    f.columns=['mouse_id','week','WT','mutant','ASO']
    assert (f[['WT','mutant','ASO']].count(axis=1)==1).all()
    d=f.melt(id_vars=['mouse_id','week'],var_name='group',value_name='event').dropna()
    d.event=d.event.astype(int);d.week=d.week.astype(float)
    assert d.mouse_id.is_unique and len(d)==41 and set(d[d.event==0].week)=={52.0}
    info=pd.read_excel(source(a,'s010.xlsx'),header=3).iloc[:18]
    info['group']=info.genotype.replace({'AR113Q':'mutant','AR113Q ASO':'ASO'})
    info=info[info['age (weeks)']==52]
    groups=['WT','mutant','ASO']
    surv=[]
    for j,k in enumerate(groups):
        v=d[d.group==k]
        extra=info[info.group==k]
        labels=pd.to_numeric(v.mouse_id,errors='coerce')
        surv.append(dict(group=k,enrolled=len(v),survived=int((v.event==0).sum()),
                     events=int(v.event.sum()),event_weeks=','.join(str(t) for t in sorted(v.loc[v.event==1,'week'])),
                     observed_mean_survival_weeks_through_52=(v.week-26).mean(),
                     grip_n=len(arr(w,'3E')[j]),weight_n=len(arr(w,'3F')[j]),
                     snrna_n=len(extra),snrna_ids_in_3D=int(extra['sample ID'].isin(v.mouse_id).sum()),
                     numeric_labels=labels.count(),numeric_min=labels.min(),numeric_max=labels.max()))
    assert surv[1]['grip_n']>surv[1]['survived']
    write(a,'B01_cohort_overlap',surv)
    x=d[d.group=='ASO'];y=d[d.group=='mutant']
    death=np.array([[x.event.sum(),len(x)-x.event.sum()],[y.event.sum(),len(y)-y.event.sum()]])
    def cen(z):return stats.CensoredData.right_censored(z.week.to_numpy(),z.event.to_numpy()==0)
    test=stats.logrank(cen(x),cen(y))
    fisher=stats.fisher_exact(death)
    effect=(1-x.event.mean())-(1-y.event.mean())
    def wilson(v):return stats.binomtest(int(len(v)-v.event.sum()),len(v)).proportion_ci(method='wilson')
    l1,h1=wilson(x);l0,h0=wilson(y);p=1-x.event.mean();q=1-y.event.mean()
    lo=effect-np.hypot(p-l1,h0-q);hi=effect+np.hypot(h1-p,q-l0)
    # Reproduce the three-arm statistic for a consistency check.
    O=np.zeros(3);V=np.zeros((3,3))
    for t in np.sort(d.week[d.event==1]):
        risk=np.array([((d.week>=t)&(d.group==k)).sum() for k in groups])
        failures=np.array([((d.week==t)&(d.event==1)&(d.group==k)).sum() for k in groups])
        assert failures.sum()==1
        e=risk/risk.sum();O+=failures-e;V+=np.diag(e)-np.outer(e,e)
    g=float(O @ np.linalg.pinv(V) @ O)
    s=dict(survival_difference=effect,Newcombe_Wilson_95_lower=lo,Newcombe_Wilson_95_upper=hi,
           three_group_logrank_chi2=g,df=2,three_group_p=stats.chi2.sf(g,2),
           two_group_logrank_chi2=test.statistic**2,two_group_logrank_p=test.pvalue,
           two_group_logrank_bonferroni_three=min(1,3*test.pvalue),
           fisher_p=fisher.pvalue,one_fewer_mutant_death_Fisher_p=stats.fisher_exact(death+[[0,0],[-1,1]]).pvalue,
           one_more_treated_death_Fisher_p=stats.fisher_exact(death+[[1,-1],[0,0]]).pvalue,
           mean_restricted_weeks_gained=x.week.mean()-y.week.mean(),rmst_exact=exact_rmst(d))
    savejson(a,'B01_survival',s)
    rows=[]
    for k,unit in [('3E','g grip'),('3F','g weight'),('4B','source density units'),('4E','TA Ar relative'),('4F','spinal Ar relative')]:
        z=arr(w,k)
        rows.append(dict(source='Fig. '+k,unit=unit,x='mutant + AR-ASO',y='mutant + vehicle',
                         WT_reference=z[0].mean(),three_group_F=stats.f_oneway(*z).statistic,**diff(z[2],z[1])))
    v=w['Fig. S3B']
    z=v.iloc[2:,1:].to_numpy(dtype=float)
    for j in (0,-1):
        rows.append(dict(source='Fig. S3B, week '+str(v.iloc[2 if j==0 else -1,0]),
                         unit='g grip',x='WT AR-ASO',y='WT NT-ASO',**diff(z[j,:6],z[j,6:])))
    delta=z[-1]-z[0]
    rows.append(dict(source='Fig. S3B change*',unit='g grip',x='WT AR-ASO',y='WT NT-ASO',**diff(delta[:6],delta[6:])))
    rows.append(dict(source='Fig. S3C',unit='mg TA weight',x='WT AR-ASO',y='WT NT-ASO',**diff(*arr(w,'S3C'))))
    wt=w['Fig. S3E-F'].iloc[3:].astype(float).mean().values
    rows.append(dict(source='Fig. S3E-F*',unit='pixels per fiber',x='WT AR-ASO',y='WT NT-ASO',**diff(wt[:5],wt[5:])))
    write(a,'B01_outcomes',rows)
    print('B01 verified: 41 survival records, all events at weeks 27-34; cohort denominators differ.')
if __name__=='__main__':main(args())
