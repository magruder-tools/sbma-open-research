"""P62a-c. Retype without using any of the calcium-regulation genes.
Preserve the donor, test day and condition hierarchy throughout.
"""
from inputs import *
from scipy.stats import t,binomtest
from itertools import combinations
from challenge import log_factors
MAIN='SLN ATP2A1 ATP2A2 CANX PLN CASQ1 CASQ2 RYR1 MYH1 MYH2 MYH7 TNNT1 TNNT3 TNNI1 TNNI2 TTN ACTA1'.split()
SUBSETS={'MYH':['MYH7','MYH2','MYH1'],'troponin':['TNNT1','TNNT3']}


def measures(v,how):
    z=v.reindex(v.index.intersection(MAIN)).copy()
    if how.startswith('RNA'):
        z=np.log2(z+.5)
    for a,b in [('SLN','ATP2A1'),('SLN','ATP2A2'),('SLN','PLN'),
                ('SLN','CANX'),('ATP2A1','CANX'),('ATP2A2','CANX'),
                ('SLN','TTN'),('SLN','ACTA1'),('PLN','ATP2A2')]:
        if a in z.index and b in z.index:
            z.loc[a+'/'+b]=z.loc[a]-z.loc[b]
    if 'SLN' in z.index and how.startswith('RNA'):
        z.loc['SLN/sum']=z.loc['SLN']-np.log2(v.loc['ATP2A1']+v.loc['ATP2A2']+.5)
    return z


def desc(v):
    v=v[np.isfinite(v)]
    n=len(v); k=np.sum(v>0)
    if n<2:return [n,k]+[None]*7
    avg=np.mean(v)
    half=np.std(v,ddof=1)*t.ppf(.975,n-1)/np.sqrt(n)
    pv=binomtest(k,np.sum(v!=0)).pvalue if np.any(v!=0) else 1.
    omit=(np.sum(v)-v)/(n-1)
    return [n,k,avg,np.median(v),avg-half,avg+half,min(omit),max(omit),pv]
FIELDS='people positive mean median lo hi omitMin omitMax pSign'


def stats(delta):
    return [[g,*desc(v.values)]for g,v in delta.iterrows()]


def paper(d,out):
    rec=[]
    for k in [9,10]:
        m=table(d,k)
        x=m.iloc[:,2:].set_axis(m.iloc[:,1])
        assert x.index.is_unique
        slow=[j for j in x if j.endswith('_slow')]
        fast=[j.replace('_slow','_fast')for j in slow]
        assert set(slow+fast)==set(x.columns)
        norm={'RNA_CPM':1e6*x/x.sum(),'RNA_median':1e6*x.div(log_factors(x))/x.sum().median()} if k==9 else {'protein':x}
        for method,u in norm.items():
            z=measures(u,method)
            delta=z[fast]-z[slow].values
            rec.extend([[method,*r]for r in stats(delta)])
    b=pd.DataFrame(rec,columns=('assay gene '+FIELDS).split())
    b.to_csv(out/'published_pair_check.csv',index=False,float_format='%.10g')


def labels(x,genes,floor):
    u=x.loc[genes].T
    share=u.div(u.sum(axis=1),axis=0)
    missing=(u.isna().any(axis=1)|(u.sum(axis=1)<=0))
    lab=share.fillna(0).idxmax(axis=1)
    return lab.where(share.max(axis=1)>=floor,'other').where(~missing,'unknown')


def aggregate(y,m,k,arm,ref,groupby,method,minimum):
    # Same number of donors per gene unless a protein is missing.
    ok=m.lab.isin([arm,ref])
    key=m.loc[ok,list(groupby)+['lab']]
    n=key.groupby(list(key)).size().unstack('lab',fill_value=0).reindex(columns=[arm,ref],fill_value=0)
    n=n[n.min(axis=1)>=minimum]
    if n.empty:return None
    u=y.loc[:,ok]
    idx=pd.MultiIndex.from_frame(key)
    if method.startswith('RNA'):
        if method=='RNA_pool':
            a=u.T.groupby(idx).sum()
            a=1e6*a.div(a.sum(axis=1),axis=0)
        else:
            a=1e6*u.div(u.sum(),axis=1)
            a=measures(a,method).T.groupby(idx).mean()
    else:a=u.T.groupby(idx).median()
    a.index=pd.MultiIndex.from_tuples(a.index,names=idx.names)
    v=a.T if method=='RNA_fiber' else measures(a.T,method)
    delta=v.xs(arm,level='lab',axis=1)[n.index]-v.xs(ref,level='lab',axis=1)[n.index]
    if len(groupby)>1:
        delta=delta.T.groupby(level='subject').mean().T
    return delta,n.sum().loc[[ref,arm]].tolist()+[len(n)]


def analyze(y,m,assay,out):
    results=[];totals=[]
    values=y if assay=='RNA' else 2**y
    for which,genes in SUBSETS.items():
        if not set(genes)<=set(y.index):continue
        for floor in [.6,.8,.9]:
            m=m.assign(lab=labels(values,genes,floor))
            totals.extend([[assay,which,floor,k,len(u),u.subject.nunique()]for k,u in m.groupby('lab')])
            options=[('all',m,['subject'])]
            if assay=='RNA':
                options.extend([('same_visit',m,['subject','test_day'])]+[(c,m[m.condition==c],['subject']) for c in ['P','H1','H2']])
            contrasts=[(genes[1],genes[0])]
            if which=='MYH':
                contrasts.extend([(genes[2],genes[0]),(genes[2],genes[1])])
            for arm,ref in contrasts:
                for block,meta,by in options:
                    for minimum in [1,3]:
                        for method in (['RNA_pool','RNA_fiber'] if assay=='RNA' else ['protein']):
                            r=aggregate(y[meta.index],meta,which,arm,ref,by,method,minimum)
                            if r is None:continue
                            delta,n=r
                            results.extend([[which,floor,arm,ref,block,minimum,method,*n,*row]for row in stats(delta)])
    col='label threshold arm ref block minFibers method nRef nArm nComparisons gene '+FIELDS
    u=pd.DataFrame(results,columns=col.split())
    a=pd.DataFrame(totals,columns='assay label threshold class fibers people'.split())
    for tag,v in [('directions',u),('availability',a)]:
        v.to_csv(out/(assay+'_'+tag+'.csv'),index=False,float_format='%.10g')


if __name__=='__main__':
    d,out=map(Path,sys.argv[1:3]);out.mkdir(parents=True,exist_ok=True)
    check(d,FILES,'--fetch' in sys.argv)
    paper(d,out)
    (r,a),(p,b)=pairs(d)
    analyze(r,a,'RNA',out)
    analyze(p,b,'protein',out)
