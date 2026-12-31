"""Multiplicity and shared-control diagnostics for two REST-related contrasts.
The 400 and 1,680 reassignments are sensitivity descriptions only.
"""
from pathlib import Path
import itertools,sys
from collections import defaultdict
import numpy as np
import pandas as pd
from source import save
from axis import allsamples,categories,preprocessing,pairs
from contrasts import design,contrast
from cord import QUESTIONS

CAND='Mid1'
OTHER='Erdr1'
EPS=1.e-10

def groups(meta):
    u=pairs(meta)
    return u['joint_to_Rest4'][1],u['joint_to_Rest3'][1]

def weights():
    c=design(6,3)
    z=np.zeros((400,2,12))
    z[:,0,:6]=c.repeat(20,axis=0)
    z[:,1,6:]=np.tile(c,(20,1))
    assert np.allclose(z.sum(2),0)
    return z

def common9():
    p=[]
    for i in itertools.combinations(range(9),3):
        t=sorted(set(range(9))-set(i))
        for j in itertools.combinations(t,3):
            z=np.zeros((2,9))
            z[0,list(i)]=1/3
            z[1,list(j)]=1/3
            z[:,sorted(set(t)-set(j))]=-1/3
            p.append(z)
    w=np.array(p)
    assert w.shape==(1680,2,9)
    assert np.allclose(w[0,0],[1/3]*3+[0.]*3+[-1/3]*3)
    assert np.allclose(w[0,1],[0.]*3+[1/3]*3+[-1/3]*3)
    return w

def collapse(a,b):
    # Express each study relative to the average of its three original controls.
    # Match by replicate suffix, then take a single log-scale average for each pair.
    x=a-a[:,3:].mean(1,keepdims=True)
    y=b-b[:,3:].mean(1,keepdims=True)
    common=(x[:,3:]+y[:,3:])/2
    z=np.c_[x[:,:3],y[:,:3],common]
    assert np.allclose(common.mean(1),0)
    return z

def sets(d,i):
    avg=np.stack([np.log2(np.mean(t,axis=1)+.5) for t in np.split(d,2,axis=1)],axis=1)
    dist=np.linalg.norm(avg-avg[i],axis=1)
    top=np.argsort(dist,kind='stable')[:501]
    hit=np.max(abs(avg-avg[i]),axis=1)<=1
    return [('transcriptome',np.arange(len(d))),('near_abundance',top),('within_twofold',np.flatnonzero(hit)),('candidate',np.array([i]))]

def distribution(z,w,j,ix,sets0,base,res,full):
    x=z @ w[0].T
    lim=-max(x[j])
    assert lim>0
    current=np.maximum(x[:,0],x[:,1])
    good=current<=-lim+EPS
    assert good[j]
    if full:
        for g in [CAND,OTHER]:
            k=ix.get_loc(g)
            s=-current[k]
            for label,idx in sets0:
                if label=='candidate' and k!=j:continue
                rank=dict(neighbors=label,gene=g,n=len(idx),target_present=bool(k in idx),
                    fold4=2**x[k,0],fold3=2**x[k,1],weaker_down_log2=s,
                    rank4=1+(x[idx,0]<x[k,0]-EPS).sum(),rank3=1+(x[idx,1]<x[k,1]-EPS).sum(),
                    rank_weaker=1+(current[idx]<current[k]-EPS).sum(),
                    both_at_least_as_down=((x[idx,0]<=x[k,0]+EPS)&(x[idx,1]<=x[k,1]+EPS)).sum())
                res['mid_ranks'].append(dict(**base,**rank))
    tables=defaultdict(list)
    # Compute all labelings on exactly the same gene universe within each setting.
    for start in range(0,len(w),40):
        z1=w[start:start+40,0] @ z.T
        z2=w[start:start+40,1] @ z.T
        dn=-np.maximum(z1,z2)
        up=np.minimum(z1,z2)
        for key,ids in sets0:
            a=dn[:,ids];b=up[:,ids]
            tables[key].append(np.c_[a.max(1),b.max(1),(a>=lim-EPS).sum(1),(b>=lim-EPS).sum(1)])
        if full and base['model']=='raw' and base['allocation']=='separate':
            for k in range(len(dn)):
                res['mid_grid'].append(dict(first=(start+k)//20+1,second=(start+k)%20+1,
                   candidate4=z1[k,j],candidate3=z2[k,j],
                   down_max=dn[k].max(),up_max=up[k].max(),down_winner=ix[np.argmax(dn[k])],
                   up_winner=ix[np.argmax(up[k])],n_down=(dn[k]>=lim-EPS).sum(),n_up=(up[k]>=lim-EPS).sum()))
    for key,ids in sets0:
        a=np.vstack(tables[key])
        dn,up,c1,c2=a.T
        assert (dn[0]>=lim-EPS) and c1[0]==good[ids].sum()
        res['mid_reassign'].append(dict(**base,scope=key,n=len(ids),reassignments=len(w),
            threshold=lim,threshold_fold=2**(-lim),fold4=2**x[j,0],fold3=2**x[j,1],
            observed_down=int(c1[0]),observed_up=int(c2[0]),any_down=(c1>0).sum(),any_up=(c2>0).sum(),
            either=((c1+c2)>0).sum(),median_down=np.median(c1),median_up=np.median(c2),
            median_max_down=np.median(dn),median_max_up=np.median(up),maximum_down=dn.max(),maximum_up=up.max()))
    return x,good

def profiles(meta,values,genes,res):
    for series,q in QUESTIONS.items():
        for age,u,v in q:
            focus=meta.series.eq(series)&meta.age.eq(age)
            num=values.loc[genes,focus&meta.group.eq(u)]
            den=values.loc[genes,focus&meta.group.eq(v)]
            assert num.shape==den.shape==(len(genes),3)
            for name in genes:
                x=num.loc[name].to_numpy();y=den.loc[name].to_numpy()
                r=contrast(np.log2(x+.5),np.log2(y+.5))
                res['mid_peers'].append(dict(series=series,age=age,numerator=u,denominator=v,
                    symbol=name,arithmetic_x=x.mean(),arithmetic_y=y.mean(),**r))

def run(folder,other,out):
    meta,_,d=allsamples(folder,other)
    first,second=groups(meta)
    both=first+second
    med1=d[first].median(1);med2=d[second].median(1)
    tag=categories(folder,d.index)
    _,_,global_center=next(preprocessing(d,meta,tag))
    res=defaultdict(list)
    def adjust(z,cut,arm):
        v=z[arm]
        u=v[cut]
        return v-u.sub(u.mean(1),axis=0).median()
    choices=[]
    for off in [.5,.1,1]:
        z=np.log2(d[both]+off)
        tag0='raw' if off==.5 else 'raw_'+str(off)
        choices.append((tag0,z,1))
        if off!=.5:continue
        chosen=pd.concat([adjust(z,med1>=1,first),adjust(z,med2>=1,second)],axis=1)
        choices+= [('center_local',chosen,1),('center_global',global_center[both],1),
                   ('lower_cut',z,.1),('higher_cut',z,3)]
    w1,w2=weights(),common9()
    for label,z,cut in choices:
        idx=z.index[(med1>=cut)&(med2>=cut)]
        assert {CAND,OTHER}<=set(idx)
        j=idx.get_loc(CAND)
        subsets=sets(d.loc[idx,both].to_numpy(),j)
        a=z.loc[idx,first].to_numpy()
        b=z.loc[idx,second].to_numpy()
        pred=None
        for grouping,az,w in [('separate',np.c_[a,b],w1),('paired_means',collapse(a,b),w2)]:
            meta0=dict(model=label,allocation=grouping,minimum_tpm=cut)
            x,good=distribution(az,w,j,idx,subsets,meta0,res,grouping=='separate')
            if pred is None:pred=x
            else:assert np.allclose(pred,x,atol=1e-10)
            if label=='raw' and grouping=='separate':
                peers=idx[good | (np.minimum(x[:,0],x[:,1])>=-max(x[j])-EPS)]
                ordered=sorted(set(list(peers)+[CAND,OTHER]))
                profiles(meta,d,ordered,res)
                for g in ordered:
                    k=idx.get_loc(g)
                    res['mid_joint'].append(dict(symbol=g,category=tag[g],median4=med1[g],median3=med2[g],
                        ratio4=2**x[k,0],ratio3=2**x[k,1],same_decrease=good[k],same_increase=min(x[k])>=-max(x[j])-EPS,
                        weak_abs_log2=min(abs(x[k]))))
        for name,y in [('Rest4',a),('Rest3',b)]:
            for g in [CAND,OTHER]:
                q=y[idx.get_loc(g)]
                res['mid_influence'].append(dict(label=label,symbol=g,comparison=name,**contrast(q[:3],q[3:])))
    for name,t in res.items():save(out,name,t)

if __name__=='__main__':run(*sys.argv[1:])
