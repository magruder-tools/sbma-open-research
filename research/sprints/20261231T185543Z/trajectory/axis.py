"""Use distinct archived libraries for the source and target contrasts in public SBMA mouse RNA."""
from collections import defaultdict
from pathlib import Path
import sys,itertools
import pandas as pd
import numpy as np
from scipy.stats import spearmanr
from source import save
from hormone import convert,categories,subset,allsamples,A,B
from contrasts import design

# Distinct library IDs for contrasts compared. Biological independence is uncertain.
def pairs(meta):
    def arms(s,p,q,age='P7'):
        def get(k):
            a=meta.index[(meta.series==s)&(meta.age==age)&(meta.group==k)]
            assert len(a)==3
            return list(a)
        return get(p)+get(q)
    a=arms(A,'AR97Q','WT');b=arms(B,'AR97Q','WT')
    t=arms(B,'T','AR97Q');aso=arms(A,'ARASO','AR97Q')
    merge=a+b
    return {
      'A_to_B':(a,b,1),'A_to_T_vs_97Q':(a,t,1),'A_to_T_vs_WT':(a,arms(B,'T','WT'),1),
      'B_to_A':(b,a,1),'B_to_ASO_vs_97Q':(b,aso,-1),'B_to_ASO_vs_WT':(b,arms(A,'ARASO','WT'),0),
      'joint_to_Rest4':(merge,arms(A,'Rest4ASO','ScrambleASO'),-1),
      'joint_to_Rest3':(merge,arms(B,'RestASO3','Scramble'),-1),
      'A_to_24Q_vs_WT':(a,arms(B,'AR24Q','WT'),0),'A_to_97Q_vs_24Q':(a,arms(B,'AR97Q','AR24Q'),1),
      'joint_to_late':(merge,arms(A,'AR97Q','WT','W13'),0),
      'joint_to_late_ASO':(merge,arms(A,'ARASO','AR97Q','W13'),0)}

def weights(n):
    # Concatenate equal-weight signed references with stratified within-study assignments.
    g=design(6,3)
    if n==6:return g
    assert n==12
    return np.c_[g.repeat(20,axis=0),np.tile(g,(20,1))]/2

def deletions(n):
    p=weights(n)[0]
    v=np.tile(p,(n+1,1))
    for j in range(n):
        i=(j//3)*3
        v[j+1,i:i+3]*=1.5
        v[j+1,j]=0
    assert np.allclose(v.sum(1),0)
    return v

def compare(d,e):
    n=len(d);assert e.shape==d.shape
    x=np.dot(d,d);y=np.dot(e,e);xy=np.dot(d,e)
    assert min(x,y)>1.e-12
    r=xy/x
    score=xy/(x*y)**.5
    return dict(n=n,reference_rms=np.sqrt(x/n),comparison_rms=np.sqrt(y/n),
        same_sign=((d*e)>1.e-12).sum(),opposed=((d*e)<-1.e-12).sum(),
        rho=spearmanr(d,e).statistic if n>2 and np.ptp(d)>1.e-12 and np.ptp(e)>1.e-12 else np.nan,
        beta=r,cosine=score,product_per_gene=xy/n,orthogonal_rms=np.sqrt(max(0,y-r*xy)/n),
        fraction_parallel=score**2)
def ensemble(a,b,L,R):
    left=L @ (a.T @ a) @ L.T
    right=R @ (b.T @ b) @ R.T
    product=L @ (a.T @ b) @ R.T
    slope=product/np.diag(left)[:,None]
    cosine=product/np.sqrt(np.diag(left)[:,None]*np.diag(right))
    return product/len(a),slope,cosine

def summary(z,src,tgt,expect):
    assert not set(src)&set(tgt)
    a=z[src].to_numpy();b=z[tgt].to_numpy()
    ns=len(src);nt=len(tgt)
    L=weights(ns);R=weights(nt)
    d=a @ L[0];e=b @ R[0]
    product,r,c=ensemble(a,b,L,R)
    summary=compare(d,e)
    assert abs(r[0,0]-summary['beta'])<1.e-8 and abs(c[0,0]-summary['cosine'])<1.e-8
    summary['expected_sign']=expect
    for name,x in [('dot',product),('cos',c)]:
        one=x[0,0]
        summary[name+'_joint_ge']=(x>=one-1.e-10).sum()
        summary[name+'_joint_le']=(x<=one+1.e-10).sum()
        summary[name+'_joint_abs_ge']=(abs(x)>=abs(one)-1.e-10).sum()
        summary[name+'_fixed_ge']=(x[0]>=one-1.e-10).sum()
        summary[name+'_fixed_le']=(x[0]<=one+1.e-10).sum()
    summary.update(joint_n=product.size,fixed_n=product.shape[1])
    _,beta,cs=ensemble(a,b,deletions(ns),deletions(nt))
    vals=np.r_[beta[0,1:],beta[1:,0]]
    summary.update(omit_one_min=vals.min(),omit_one_max=vals.max(),
        omit_one_per_contrast_min=beta[1:,1:].min(),omit_one_per_contrast_max=beta[1:,1:].max())
    om=[]
    for i,k in enumerate(src,1):om.append(dict(gsm=k,which='source',beta=beta[i,0],cosine=cs[i,0]))
    for j,k in enumerate(tgt,1):om.append(dict(gsm=k,which='target',beta=beta[0,j],cosine=cs[0,j]))
    denom=np.dot(d,d)
    base=b[:,3:].mean(1)
    scores=[dict(gsm=k,score=(d @ (b[:,i]-base))/denom) for i,k in enumerate(tgt)]
    assert abs(np.mean([r['score'] for r in scores[:3]])-summary['beta'])<1.e-10
    return summary,om,scores,d,e

def preprocessing(d,meta,tag):
    main=meta.age.eq('P7')&meta.group.isin(['WT','AR97Q','T','ARASO'])
    assert main.sum()==18
    med=d.loc[:,main].median(1)
    main_mask=(med>=1)&tag.eq('autosomal')
    settings=[('primary',.5,'center',main_mask),('raw',.5,'TPM',main_mask),
      ('mito',.5,'non_mito',main_mask),('sd',.5,'sd',main_mask),
      ('all_symbols',.5,'center',med>=1),('all_except_XY',.5,'center',(med>=1)&~tag.eq('sex'))]
    for off in [.1,1]:
        settings.append(('plus_'+str(off),off,'center',main_mask))
    for cut in [.1,5,10]:
        settings.append(('min_'+str(cut),.5,'center',(med>=cut)&tag.eq('autosomal')))
    for label,off,rule,mask in settings:
        x=d.copy()
        # Day-seven centering within study, using only masked genes. For the ancillary
        # arms use the same per-gene reference and scale learned in the 9-sample file.
        for series in [A,B]:
            s=meta.series.eq(series)
            tr=s&main
            assert tr.sum()==9
            v=np.log2(d.loc[:,s]+off)
            if rule in ('TPM','non_mito'):
                u=convert(d.loc[:,s],off,rule,mask)
            else:
                middle=v.loc[mask,tr].mean(1)
                u=v-v.loc[mask].sub(middle,axis=0).median(0)
                if rule=='sd':u=u.div(u.loc[:,tr].std(1).clip(lower=.1),axis=0)
            x.loc[:,s]=u
        yield label,mask,x

def run(folder,other,source,out):
    meta,records,d=allsamples(folder,other)
    tag=categories(folder,d.index)
    sets=subset(source,d)
    sets={k:v for k,v in sets.items() if len(v)>1}
    panels=pairs(meta)
    result=defaultdict(list)
    for label,mask,x in preprocessing(d,meta,tag):
        z=x.loc[mask]
        for name,(src,tgt,expect) in panels.items():
            key=dict(model=label,comparison=name)
            v,om,sc,d0,e0=summary(z,src,tgt,expect)
            result['axis_comparisons'].append(dict(**key,**v))
            if label not in ['primary','raw','all_symbols']:continue
            result['axis_influence'].extend(dict(**key,**r) for r in om)
            result['axis_scores'].extend(dict(**key,**r) for r in sc)
            for what,y in [('largest_source',np.abs(d0)),('largest_contributors',np.abs(d0*e0))]:
                order=np.argsort(-y,kind='stable')
                for n in [1,10,100,int(np.ceil(len(d0)*.1))]:
                    keep=order[n:]
                    result['axis_trim'].append(dict(**key,rule=what,excluded=n,**compare(d0[keep],e0[keep])))
            contributions=d0*e0
            for which,picks in [('positive',np.argsort(-contributions)[:10]),('negative',np.argsort(contributions)[:10])]:
                for j,i in enumerate(picks):
                    result['axis_contributors'].append(dict(**key,direction=which,rank=j+1,symbol=z.index[i],
                       source=d0[i],target=e0[i],product=contributions[i]))
            for k,gs in sets.items():
                u=x.loc[gs]
                effects,other_rows,_,p,q=summary(u,src,tgt,expect)
                result['axis_panels_'+label].append(dict(**key,panel=k,source_fold=2**p.mean(),target_fold=2**q.mean(),
                    **effects))
    for k,v in result.items():save(out,k,v)
if __name__=='__main__':
    run(*sys.argv[1:])
