"""X12d and X12e. The prespecified target windows in all eight other GSE193539 runs."""
import sys,os
import numpy as np,pandas as pd
from pathlib import Path
from extension import root,read,setup,extra,mapping,write,augment
def match(t,keys):
    high=t[t.Whigh.eq(True)]
    low=t[t.Whigh.eq(False)]
    # Average all controls in a stratum. Each high position gets equal weight, controls may be reused.
    avg=low.groupby(keys,observed=True).f.agg(['mean','size'])
    h=high.join(avg,on=keys).dropna(subset=['mean'])
    return dict(strata='_'.join(keys),available=len(high),supported=len(h),matched_alt=h.a.sum(),
        target_votes=h.n.sum(),target=h.f.mean(),comparator=h['mean'].mean(),
        target_by_vote=h.a.sum()/h.n.sum() if h.n.sum() else None,
        comparator_by_vote=np.average(h['mean'],weights=h.n) if len(h) else None,
        supported_strata=len(h.groupby(keys)),minimum_controls=h['size'].min())
def stat(t):
    return dict(positions=len(t),genes=t.gene.nunique(),ref=t.b.sum(),alt=t.a.sum(),third=t.e.sum(),
        fraction=t.f.mean(),pooled=t.a.sum()/t.n.sum() if len(t) else None,
        positive_genes=t.loc[t.a>0,'gene'].nunique(),positive_positions=(t.a>0).sum())
def parse(tag,q):
    h=q[q.Whigh.eq(True)]
    low=q[q.Whigh.eq(False)]
    return [dict(**tag,panel=k,**stat(v)) for k,v in [('Whigh',h),('remainder',low),
      ('DThigh',q[q.DThigh.eq(True)]),('middle',q[q.other.eq(True)]),('X01_neural',q[q.X01_neural.eq(True)]),
      ('broad',q[q.broad.eq(True)]),('all',q)]]
def deletion(t):
    # Full range after removing any one gene from the W-high group.
    x=t[t.Whigh.eq(True)]
    y=t[t.Whigh.eq(False)]
    if not len(x) or not len(y):return {}
    g=x.groupby('gene').agg({'n':'sum','a':'sum','f':['sum','size']})
    g.columns=['n','a','s','k']
    raw=x.f.mean()-y.f.mean()
    byvote=x.a.sum()/x.n.sum()-y.a.sum()/y.n.sum()
    z=(x.f.sum()-g.s)/(len(x)-g.k)-y.f.mean()
    v=(x.a.sum()-g.a)/(x.n.sum()-g.n)-y.a.sum()/y.n.sum()
    # For a comparator gene, the largest increase in the comparator mean gives the smallest gap.
    h=y.groupby('gene').agg({'n':'sum','a':'sum','f':['sum','size']})
    h.columns=['n','a','s','k']
    w=x.f.mean()-(y.f.sum()-h.s)/(len(y)-h.k)
    u=x.a.sum()/x.n.sum()-(y.a.sum()-h.a)/(y.n.sum()-h.n)
    return dict(difference=raw,min_diff=min(z.min(),w.min()),max_diff=max(z.max(),w.max()),
          pooled_difference=byvote,min_pooled=min(v.min(),u.min()),max_pooled=max(v.max(),u.max()))
def compare(w,dt,info,m,out):
    rows=[];depth=[];delete=[];genes=[];scaling=[]
    first=read('counts.tsv')
    other=first[first.study.isin(['166655','185977'])]
    diet=first[(first.study=='260764')&first.group.str.contains('C57')]
    hippo=first[first.group=='hippo_C57BL/6J']
    assert other.run.nunique()==12 and diet.run.nunique()==2 and hippo.run.nunique()==1
    for i in [2,0,3]:
        a=augment(w,info,m,i)
        lookup=a[['f','n']].rename(columns={'f':'fw','n':'nw'})
        for label,x in list(dt.groupby('group'))+[('muscle_external',other),('diet_C57',diet),('hippocampus_C57',hippo)]:
            sbma=label in ('D','T')
            if not sbma and i!=2:continue
            t=augment(x,info,m,i).join(lookup)
            for filt,s in [('base',t),('strict',t[t.strict])]:
                meta=dict(label=label,quality=i,filter=filt,run='all')
                for rule,v in [('all',s),('W90',s[s.fw>=.9]),('W90_depth3',s[(s.fw>=.9)&(s.nw>=3)])]:
                    rows+=parse(dict(**meta,rule=rule),v)
                    if rule!='W90' or not sbma:continue
                    delete.append(dict(**meta,**deletion(v)))
                    v=v.copy()
                    v['Wbin']=np.floor(np.log2(v.nw))
                    for keys in [['chr','n'],['chr','n','Wbin']]:
                        depth.append(dict(**meta,**match(v,keys)))
                    if i==2 and filt=='base':
                        for (gene,chrom),g in v[v.Whigh.eq(True)].groupby(['gene','chr']):
                            genes.append(dict(label=label,gene=gene,chr=chrom,symbol=g.symbol.iloc[0],**stat(g)))
            if i==2 and sbma:
                for run,g in x.groupby('run'):
                    q=augment(g,info,m,i).join(lookup)
                    rows+=parse(dict(label=label,quality=i,filter='base',run=run,rule='W90'),q[q.fw>=.9])
                for marker in ['limb10','m05','limb20']:
                    wsum=int(a.loc[a[marker].eq(True),'b'].sum())
                    source=int(t.loc[t[marker].eq(True),'b'].sum())
                    cases=x.run.nunique()
                    beta=.00189617249 if label=='D' else .005139858091
                    scaling.append(dict(group=label,marker=marker,reference_in_W=wsum,reference_in_group=source,
                         libraries=cases,multiplier=beta,prediction=source*beta*4/cases,
                         implied_scale=wsum*cases/(source*4)))
    for name,r in [('reciprocal',rows),('match',depth),('deletion',delete),('high_genes',genes),('scale_check',scaling)]:
        write(r,out/('x12_'+name+'.csv'))
def run(cache,scratch,out):
    for d in [cache,scratch,out]:assert root!=d and root not in d.parents
    os.chdir(scratch)
    compare(read('w_full.tsv'),extra(cache,'DT'),setup(cache),mapping(),out)
if __name__=='__main__':run(*(Path(p).resolve() for p in sys.argv[1:]))
