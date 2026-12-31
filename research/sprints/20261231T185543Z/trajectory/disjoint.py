"""Cross-products with putative same-animal pairs removed. No animal identity is assumed known."""
from collections import defaultdict
from itertools import combinations,permutations,product
from pathlib import Path
import sys
import pandas as pd
import numpy as np
from axis import pairs,preprocessing,categories,allsamples,subset
from mouse_pairing import triples,chroms
from source import save

PERMS=list(permutations(range(3)))
SPLITS=list(combinations(range(3),1))+list(combinations(range(3),2))
I=np.arange(3)

def groups(v):
    a=v['A_P7_AR97Q']+v['A_P7_WT']
    b=v['B_P7_AR97Q']+v['B_P7_WT']
    c=v['A_P7_Rest4ASO']+v['A_P7_ScrambleASO']
    d=v['B_P7_RestASO3']+v['B_P7_Scramble']
    return {
        'A_to_B':(a,b,[(0,0),(1,1)]),
        'A_to_T_vs_97Q':(a,v['B_P7_T']+b[:3],[(0,1)]),
        'A_to_T_vs_WT':(a,v['B_P7_T']+b[3:],[(1,1)]),
        'B_to_A':(b,a,[(0,0),(1,1)]),
        'B_to_ASO_vs_97Q':(b,v['A_P7_ARASO']+a[:3],[(0,1)]),
        'B_to_ASO_vs_WT':(b,v['A_P7_ARASO']+a[3:],[(1,1)]),
        'A_to_24Q_vs_WT':(a,v['B_P7_AR24Q']+b[3:],[(1,1)]),
        'A_to_97Q_vs_24Q':(a,b[:3]+v['B_P7_AR24Q'],[(0,0)]),
        'Rest4_to_Rest3':(c,d,[(1,1)])}

def moment(u):
    # Input is gene by six, with 3 samples in each group.
    z=u[:,:3].mean(1)-u[:,3:].mean(1)
    p=(z*z).mean()
    var=(u[:,:3].var(1,ddof=1)+u[:,3:].var(1,ddof=1)).mean()/3
    return p,p-var

def evaluate(x,y,common):
    n=x.shape[0]
    assert x.shape==y.shape==(n,6)
    full=np.array([1,1,1,-1,-1,-1],float)/3
    xx=x-x.mean(1,keepdims=True)
    yy=y-y.mean(1,keepdims=True)
    g=xx.T @ yy/n
    left=xx.T @ xx/n;right=yy.T @ yy/n
    base=full @ g @ full
    p0,p=moment(x)
    q0,q=moment(y)
    assert min(p0,q0)>1.e-15
    assert abs(full @ left @ full-p0)<1.e-9
    assert abs(full @ right @ full-q0)<1.e-9
    # In each common arm replace the nine-pair mean by the six-pair mean.
    def drop(matrix,i,j,perm):
        block=matrix[np.ix_(3*i+I,3*j+np.array(perm))]
        sign=(-1)**(i+j)
        return sign*((block.sum()-np.trace(block))/6-block.mean())
    identity=PERMS[0]
    for gram,unscaled,power in [(left,p0,p),(right,q0,q)]:
        assert abs(unscaled+sum(drop(gram,i,i,identity) for i in (0,1))-power)<1.e-9
    corrections=np.array([sum(drop(g,i,j,k) for (i,j),k in zip(common,perm)) for perm in product(PERMS,repeat=len(common))])
    assert abs(corrections.mean())<1.e-9
    adjust=base+corrections[0]
    # Disjoint splits never use a potentially repeated animal on both sides.
    split=[]
    for choices in product(SPLITS,repeat=len(common)):
        u=full.copy()
        v=full.copy()
        for (i,j),first in zip(common,choices):
            chosen=np.isin(I,first)
            u[3*i+I]=(-1)**i*chosen/chosen.sum()
            v[3*j+I]=(-1)**j*(~chosen)/(~chosen).sum()
            assert not set(I[u[3*i+I]!=0])&set(I[v[3*j+I]!=0])
        xy=u @ g @ v
        # Use norms of split estimates for descriptive cosines only.
        uv=(u @ left @ u)*(v @ right @ v)
        split.append(dict(source_kept='|'.join(''.join(str(k+1) for k in t) for t in choices),
            product_per_gene=xy,cosine=xy/np.sqrt(uv) if uv>1.e-26 else np.nan))
    m=np.array([r['product_per_gene'] for r in split])
    assert abs(adjust-m.mean())<1.e-9
    row=dict(n=n,common_groups=len(common),original_product=base,disjoint_product=adjust,
       difference=adjust-base,original_projection=base/p0,projection_fixed_length=adjust/p0,
       original_cosine=base/np.sqrt(p0*q0),scaled_product=adjust/np.sqrt(p0*q0),
       left_raw_power=p0,right_raw_power=q0,left_signal_power=p,right_signal_power=q,
       scaled_by_signal=adjust/np.sqrt(p*q) if min(p,q)>1.e-12 else np.nan,
       lowest_across_pairings=base+corrections.min(),highest_across_pairings=base+corrections.max(),
       alternative_pairings=len(corrections)-1,splits=len(split),positive=(m>1.e-12).sum(),
       negative=(m< -1.e-12).sum(),minimum=m.min(),maximum=m.max())
    return row,split

def run(folder,other,source,out):
    meta,records,d=allsamples(folder,other)
    v=triples(meta)
    comps=groups(v)
    original=pairs(meta)
    for name,(a,b,match) in comps.items():
        if name in original:
            assert a==original[name][0] and b==original[name][1]
    info=chroms(folder,d.index)
    panel={k:g for k,g in subset(source,d).items() if len(g)>1}
    panel.update({k:[k] for k in ['Mid1','Erdr1','Uts2','Uts2b','Fam135b','Prkg1','Rest']})
    axis=pd.read_csv(Path(__file__).resolve().parent/'results'/'axis_comparisons.csv').set_index(['model','comparison'])
    result=defaultdict(list)
    def check(label,x,mode):
        for name,(src,tgt,common) in comps.items():
            key=dict(type=mode,model=label,comparison=name)
            row,sp=evaluate(x[src].to_numpy(),x[tgt].to_numpy(),common)
            if mode=='whole' and (label,name) in axis.index:
                expected=axis.loc[label,name]
                assert abs(row['original_cosine']-expected.cosine)<1.e-8
                assert abs(row['original_projection']-expected.beta)<1.e-8
            result['disjoint_'+mode].append(dict(**key,**row))
            if (mode=='whole' and label in ('primary','raw')) or label in ['maturation','qPCR_genes','Mid1','Erdr1']:
                result['disjoint_splits'].extend(dict(**key,**r) for r in sp)
    for label,mask,x in preprocessing(d,meta,categories(folder,d.index)):
        check(label,x.loc[mask],'whole')
        if label!='primary':continue
        for k,gs in panel.items():check(k,x.loc[gs],'panels')
        ok=mask&info.biotype.eq('protein_coding')
        for k in (0,500,1000,2000):
            check('coding_'+str(k),x.loc[ok&(info.length>=k)],'whole')
        for n in range(1,20):check('chr'+str(n),x.loc[mask&info.chrom.eq('chr'+str(n))],'chromosome')
        for key in ['maturation','myelin_control','neuron_control']:
            check('without_'+key,x.loc[mask&~d.index.isin(panel[key])],'whole')
    for k,rows in result.items():save(out,k,rows)

if __name__=='__main__':run(*sys.argv[1:])
