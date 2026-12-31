"""Stress tests of cell-source comparisons, separate from animal-level inference."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr,rankdata
from scipy.optimize import linear_sum_assignment
from nuclei import LIBS,WEEKS,CAND,checked,save
from effects import published,rho
from independent import nonoverlap
from references import reference,POS,NEG
from transfer import eligible_controls,rates

def extreme_sets(p):
    return {'top20':list(p.key[:20]),'upper100':list(p.key[:100]),'lower100':list(p.key[-100:])}

def amounts(folder,d,out):
    # Independently recompute the IP versus input comparison, including alternate size factors.
    q=pd.read_csv(checked(folder,'GSE225308_GeneMatrix_RawCounts.txt.gz'),sep='\t',index_col=0)
    ix=[n for n in q.columns if 'naive-' in n]
    a=q[ix]
    assert len(ix)==6
    u=a.to_numpy()[:,[0,2,4]];v=a.to_numpy()[:,[1,3,5]]
    factor={'total':a.sum().to_numpy()/1e6,'raw':np.ones(6)}
    for m in [6,24]:
        z=q.iloc[:,:m]
        w=np.log(z.loc[z.min(axis=1)>0].to_numpy())
        sf=np.exp(np.median(w-w.mean(axis=1,keepdims=True),axis=0))[:6]
        factor['median_ratio_'+str(m)]=sf*np.median(a.sum()/sf)/1e6
    factors=[];summary=[];pub=published(folder)
    linkage=d[['key','id','input_cpm','tagged_cpm','tagged_median']].set_index('id')
    for norm,adj in factor.items():
        for i,k in enumerate(ix):
            factors.append(dict(method=norm,sample=k,divisor=adj[i]))
        pooled=np.log2((v/adj[1::2]+.5)/(u/adj[::2]+.5))
        m=linkage.join(pd.DataFrame(pooled,columns=['S21','S22','S23'],index=a.index))
        m['center']=m[['S21','S22','S23']].median(axis=1)
        if norm=='total':
            assert np.allclose(m.center,m.tagged_median,atol=1e-9,equal_nan=True)
        for week in WEEKS:
            for label,genes in extreme_sets(pub[week]).items():
                g=m[m.key.isin(genes)].dropna(subset=['center'])
                expressed=g[g.input_cpm+g.tagged_cpm>=2]
                ratios=expressed[['S21','S22','S23']]
                summary.append(dict(week=week,group=label,scaling=norm,mapped=len(g),mapped_up=(g.center>0).sum(),
                    expressed=len(expressed),enriched=(expressed.center>0).sum(),median=expressed.center.median(),
                    all_positive=(ratios.min(axis=1)>0).sum(),all_negative=(ratios.max(axis=1)<0).sum(),
                    positive_S21=(ratios.S21>0).sum(),positive_S22=(ratios.S22>0).sum(),positive_S23=(ratios.S23>0).sum()))
    save(out,'enrichment_scaling',summary)
    save(out,'scales',factors)

def challenge_sets(folder,d,out):
    p=published(folder)[6]
    ban=nonoverlap(folder)|set(pd.read_csv(Path(out)/'new_markers.csv').gene)
    tails=extreme_sets(p)
    return ban,set(tails['upper100']+tails['lower100'])

def measured(d,cache,week,panel,gate='ol'):
    a,ac,n=rates(cache,'A'+str(week),panel,gate)
    w,wc,m=rates(cache,'W'+str(week),panel,gate)
    ps=5000/min(ac.sum(),wc.sum())
    x=d.assign(mean_rate=(a+w)/2,contrast=np.log2((a+ps)/(w+ps)),raw=(ac+wc),wt_rate=w)
    return x[x['unique']&(x.span>0)&(x.exon>0)&(x.biotype=='protein_coding')&(x.raw>=50)&
           (x.input_cpm+x.tagged_cpm>=2)].copy()

def partial(x):
    u=x[['tagged_median','contrast']].rank().to_numpy()
    c=x[['span','exon','mean_rate','input_cpm']].rank().to_numpy()
    design=np.column_stack([np.ones(len(x)),c])
    y=u-design @ np.linalg.lstsq(design,u,rcond=None)[0]
    return np.corrcoef(y.T)[0,1]

def match(x,radius):
    # Maximize number of pairs satisfying both calipers, then minimize total log distance.
    # ±0.25 in log2 is a 1.189-fold ratio. No replacement.
    u=x[x.tagged_median<=-1].sort_values('key')
    v=x[x.tagged_median>=1].sort_values('key')
    a=np.abs(np.log2(u.mean_rate.to_numpy())[:,None]-np.log2(v.mean_rate.to_numpy())[None,:])
    b=np.abs(np.log2(u.span.to_numpy())[:,None]-np.log2(v.span.to_numpy())[None,:])
    ok=(a<=radius)&(b<=radius)
    r,c=linear_sum_assignment(np.where(ok,a+b,1e6))
    good=ok[r,c]
    i,j=r[good],c[good]
    upper=u.contrast.to_numpy()[i];lower=v.contrast.to_numpy()[j]
    return dict(pairs=len(i),depleted_median=np.median(upper),enriched_median=np.median(lower),
                median_difference=np.median(upper-lower),depleted_larger=(upper>lower).sum(),
                distance_mean_rate=np.median(a[i,j]),distance_span=np.median(b[i,j]))

def paired(folder,cache,out,d):
    ban,tail=challenge_sets(folder,d,out)
    rows=[]
    for week in WEEKS:
        for panel in ['external','initial','both']:
            s=measured(d,cache,week,panel)
            s=s[~s.key.isin(ban)]
            for condition,frame in [('all_except_markers',s),('drop_both_100',s[~s.key.isin(tail)])]:
                row=dict(week=week,gate=panel,selection=condition,expressed=len(frame),
                    rho=rho(frame.tagged_median,frame.contrast),partial=partial(frame))
                for radius in [.25,.125]:
                    rows.append(dict(**row,caliper=radius,**match(frame,radius)))
    save(out,'matched_enrichment',rows)

def comparators(folder,cache,out,d):
    ban,tail=challenge_sets(folder,d,out)
    p=published(folder)[6]
    logs=[];detail=[]
    for week in WEEKS:
        s=measured(d,cache,week,'external')
        controls=s[~s.key.isin(ban|tail)]
        for label,genes in extreme_sets(p).items():
            for method in ['abundance','span_and_abundance','span_abundance_and_tagged']:
                tmp=[]
                for g in s[s.key.isin(genes)].itertuples():
                    x=np.log2(controls.mean_rate/g.mean_rate)
                    y=np.log2(controls.span/g.span)
                    z=controls.tagged_median-g.tagged_median
                    distance=x*x
                    if 'span' in method:distance+=y*y
                    if 'tagged' in method:distance+=z*z
                    i=distance.nsmallest(10).index
                    xx=controls.loc[i]
                    q=dict(week=week,group=label,match=method,gene=g.key,change=g.contrast,reference=xx.contrast.median(),
                           median_span_distance=abs(y.loc[i]).median(),median_rate_distance=abs(x.loc[i]).median(),
                           median_tag_distance=abs(z.loc[i]).median(),tagged=g.tagged_median,reference_tagged=xx.tagged_median.median(),
                           higher_than=(g.contrast>xx.contrast).sum(),excess=g.contrast-xx.contrast.median())
                    tmp.append(q)
                    if label=='top20':detail.append(q)
                t=pd.DataFrame(tmp)
                logs.append(dict(week=week,group=label,match=method,n=len(t),median_change=t.change.median(),
                    reference_median=t.reference.median(),higher=(t.excess>0).sum(),median_excess=t.excess.median(),
                    median_tagged=t.tagged.median(),reference_tagged=t.reference_tagged.median(),
                    median_span_distance=t.median_span_distance.median(),median_rate_distance=t.median_rate_distance.median(),
                    median_tag_distance=t.median_tag_distance.median()))
    save(out,'nearest',logs);save(out,'nearest_top20',detail)

if __name__=='__main__':
    assert __debug__
    folder,cache,out=sys.argv[1:]
    d=reference(cache)
    amounts(folder,d,out)
    paired(folder,cache,out,d)
    comparators(folder,cache,out,d)
