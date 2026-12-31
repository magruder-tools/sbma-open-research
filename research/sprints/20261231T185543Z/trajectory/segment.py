"""External contrasts versus the 42 spinal RNA profiles. Descriptive, no anatomical calls."""
from pathlib import Path
from collections import defaultdict
from itertools import combinations
import sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from levels import get,basis,REG,HOX
from mouse_pairing import triples
from axis import weights,deletions
from source import save

def arms(v):
    return {name:v[a]+v[b] for name,a,b in [
      ('Rest4','A_P7_Rest4ASO','A_P7_ScrambleASO'),('Rest3','B_P7_RestASO3','B_P7_Scramble'),
      ('T','B_P7_T','B_P7_AR97Q'),('ARASO','A_P7_ARASO','A_P7_AR97Q'),
      ('A97','A_P7_AR97Q','A_P7_WT'),('B97','B_P7_AR97Q','B_P7_WT'),
      ('B24','B_P7_AR24Q','B_P7_WT'),('late97','A_W13_AR97Q','A_W13_WT'),
      ('lateASO','A_W13_ARASO','A_W13_AR97Q'),('WT_age','A_W13_WT','A_P7_WT')]}
def hoxmask(index):return np.array([bool(HOX.fullmatch(g)) for g in index])
def control_splits(a,b):
    # Paired control IDs by number across deposits are possible, unverified.
    for n in (1,2):
        for s in combinations(range(3),n):
            t=sorted(set(range(3))-set(s))
            yield (''.join(str(j+1) for j in s),a[:3].mean()-a[3+np.array(s)].mean(),b[:3].mean()-b[3+np.array(t)].mean())

def score(z,arms_,key,tab,verbose):
    # genes high in brachial/cervical minus genes high in caudal, each arm divided by 2.
    # Index order is fixed outside the SBMA effect comparisons.
    half=len(z)//2
    assert half*2==len(z)
    signed=z.copy()
    signed.iloc[half:]*=-1
    v=signed.mean(0)
    w=weights(6);e=deletions(6)
    for tag,ids in arms_.items():
        a=v[ids].to_numpy()
        d=w @ a
        om=e[1:] @ a
        y=z[ids].to_numpy() @ w[0]
        assert abs(d[0]-(y[:half].mean()-y[half:].mean())/2)<1.e-10
        tab['scores'].append(dict(**key,arm=tag,score=d[0],high_mean=y[:half].mean(),low_mean=y[half:].mean(),
             high_median=np.median(y[:half]),low_median=np.median(y[half:]),
             signed_median=np.median(np.r_[y[:half],-y[half:]]),high_positive=(y[:half]>0).sum(),low_negative=(y[half:]<0).sum(),
             smallest_omit=om.min(),largest_omit=om.max(),relabel_le=(d<=d[0]+1.e-10).sum(),relabel_n=20))
        if verbose:
            for g,o in zip(ids,om):tab['influence'].append(dict(**key,arm=tag,omit=g,value=o))
    if verbose:
        for g,o in v.items():tab['sample'].append(dict(**key,gsm=g,value=o))
        for i,a,b in control_splits(v[arms_['Rest4']].values,v[arms_['Rest3']].values):
            tab['splits'].append(dict(**key,first_scramble=i,Rest4=a,Rest3=b,mean=(a+b)/2))
def run(glia,folder,geneinfo,out):
    meta,raw,mask,x=basis(glia,folder)
    v=triples(meta);t=arms(v)
    p,refs=get(folder,geneinfo,mask,out)
    hox=x.index[hoxmask(x.index)]
    group={g:int(HOX.fullmatch(g).group(1)) for g in hox}
    tab=defaultdict(list)
    for g in hox:
        d=dict(gene=g,paralog=group[g],eligible=mask[g],median_P7=raw.loc[g,meta.age=='P7'].median())
        for k,s in v.items():d[k]=raw.loc[g,s].mean()
        for k,s in t.items():d[k]=x.loc[g,s[:3]].mean()-x.loc[g,s[3:]].mean()
        tab['Hox'].append(d)
    for g in hox:
        for k,s in v.items():
            for sam in s:tab['loci'].append(dict(gene=g,paralog=group[g],arm=k,gsm=sam,tpm=raw.at[g,sam],log2=x.at[g,sam]))
    for subset,pick in [('all',hox),('eligible',[g for g in hox if mask[g]]),('except_5',[g for g in hox if mask[g] and g!='Hoxa5'])]:
        for k,s in t.items():
            y=x.loc[pick,s].to_numpy() @ weights(6)[0]
            n=np.array([group[g] for g in pick])
            r=y[(n>=3)&(n<=5)];b=y[(n>=9)&(n<=11)]
            tab['order'].append(dict(subset=subset,arm=k,n=len(n),rho=spearmanr(n,y).statistic,
                       high_n=len(r),high=r.mean(),low_n=len(b),low=b.mean(),score=(r.mean()-b.mean())/2))
    # Equal ranks in the three reference datasets. No extra vote for correlated fractions.
    joint=p[['P8_B','adult','V2a_neg']].dropna()
    j=(joint.min(1)>0)|(joint.max(1)<0)
    p['concordant']=((joint.rank(pct=True)-.5).mean(1))[j]
    for name in p:
        primary=name in REG+['P8_T','concordant']
        v=p[name].dropna().sort_index()
        for exclude in ((False,True) if primary else (True,)):
            a=v[~hoxmask(v.index)] if exclude else v
            u=a.values
            key=dict(reference=name,exclude_Hox=exclude)
            if primary:
                for k,s in t.items():
                    y=x.loc[a.index,s].to_numpy() @ weights(6)[0]
                    tab['alignment'].append(dict(**key,arm=k,n=len(a),cosine=np.dot(u,y)/np.linalg.norm(u)/np.linalg.norm(y),
                       rho=spearmanr(u,y).statistic,same=(u*y>0).sum(),slope=np.dot(u,y)/np.dot(u,u)))
            for n in ([100,25,500] if primary else [100]):
                assert min((a>0).sum(),(a<0).sum())>=n
                names=a.nlargest(n).index.append(a.nsmallest(n).index)
                assert names.is_unique
                if primary and n==100:
                    for i,g in enumerate(names):
                        tab['members'].append(dict(**key,gene=g,rank=i%n+1,side='high' if i<n else 'low',reference_value=a[g]))
                score(x.loc[names],t,dict(**key,n_each=n),tab,primary and n==100)
    for label,rows in tab.items():
        save(out,'segment_'+label,rows)
    data=pd.DataFrame(tab['scores'])
    print(data.loc[(data.n_each==100)&data.exclude_Hox&data.reference.isin(REG+['P8_T','concordant'])].pivot(
              index='reference',columns='arm',values='score').round(3))
if __name__=='__main__':run(*sys.argv[1:])
