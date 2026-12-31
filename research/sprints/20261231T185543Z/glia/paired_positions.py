"""Within-transcript array comparisons independent of candidate selection.
Expressions are compared across positions on shared annotated transcripts.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from nuclei import save
from cord_array import status,STAGE,groups,TAGS
from platform_check import SIX
from chip_reader import polish
from cord_panels import contrast

def load(cache):
    pos=pd.read_csv(Path(cache)/'position_pairs.csv')
    t,y,pre=status(cache)
    assert np.array_equal(t.probe.to_numpy()[pos.k_near],pos.near)
    assert np.array_equal(t.probe.to_numpy()[pos.k_far],pos.far)
    use=t.index.isin(set(pos.k_near)|set(pos.k_far)|set(t.index[t.gene.isin(SIX)]))
    z=t[use].copy()
    return pos,t,y,pre,z

def adjusted(cache,z,name='adjusted',exact=True):
    a=np.load(Path(cache)/('chip_'+name+'.npy'),mmap_mode='r',allow_pickle=False)
    ok=np.load(Path(cache)/'chip_best.npy',allow_pickle=False)
    result=[]
    for r in z.itertuples():
        s=slice(r.start,r.start+r.oligos)
        b=a[s]
        result.append(polish((b[ok[s]] if exact else b).astype(float)))
    return pd.DataFrame(np.stack(result),index=z.index,columns=TAGS)

def metrics(far,near,stage):
    a,b,w=groups(stage)
    delta=far-near
    d=lambda z:z[:,a].mean(1)-z[:,b].mean(1)
    return d(far),d(near),d(delta)

def panels(pos,t,y,pre):
    keep=~pos.gene.isin(SIX)&pos.separated
    far=pos.k_far.to_numpy();near=pos.k_near.to_numpy()
    full=pre[far,:18].all(1)&pre[near,:18].all(1)
    exact=(t.iloc[far].unique_best==t.iloc[far].oligos).to_numpy()&(t.iloc[near].unique_best==t.iloc[near].oligos).to_numpy()
    close=(pos.distance<500)
    return dict(all=keep,adjacent=keep&close,far1000=keep&(pos.distance>=1000),
       far3000=keep&(pos.distance>=3000),long5000=keep&(pos.distance>=5000),
       far3000_full=keep&(pos.distance>=3000)&full,
       far3000_ideal=keep&(pos.distance>=3000)&full&exact,
       far3000_toward_end=keep&(pos.distance>=3000)&(pos.dist_near<500),
       matched_extent=keep&(pos.dist_near<=700)&(pos.dist_far>=4000)&(pos.dist_far<=8000)&full,
       beyond_half=keep&(pos.coverage>=.5)&full)

def run(folder,cache,out):
    pos,t,y,pre,z=load(cache)
    rules=panels(pos,t,y,pre)
    obs=[];summaries=[];series=[];direct=[];support=[]
    key=lambda g,p:p.index[p.probe.eq(g)][0]
    controls={}
    for label,id_ in [('actb','b-ActinMur/M12481'),('gapdh','GapdhMur/M32599')]:
        controls[label]=y[key('AFFX-'+id_+'_5_at',t)]-y[key('AFFX-'+id_+'_3_at',t)]
    for scale in ('submitted','adjusted','uncorrected'):
        print(scale,len(z),flush=True)
        u=pd.DataFrame(y[z.index],index=z.index,columns=TAGS) if scale=='submitted' else adjusted(cache,z,scale)
        u.to_csv(Path(cache)/('paired_'+scale+'.tsv.gz'),sep='\t')
        far=u.loc[pos.k_far].to_numpy()
        near=u.loc[pos.k_near].to_numpy()
        delta=far-near
        for age,band in STAGE.items():
            a,b,w=groups(age)
            df,dn,d=metrics(far,near,age)
            for group,select in rules.items():
                sel=select.to_numpy()
                if sel.sum()<3:continue
                v=delta[sel].mean(0)
                summaries.append(dict(scale=scale,age=band,group=group,n=sel.sum(),fraction_larger=(d[sel]>0).mean(),
                    median_ratio=np.exp2(np.median(d[sel])),rho_distance=spearmanr(d[sel],pos.distance[sel]).statistic,
                    near_ratio=2**dn[sel].mean(),far_ratio=2**df[sel].mean(),**contrast(v[a],v[b])))
            for i in pos.index[pos.gene.isin(SIX)]:
                ent=pos.loc[i]
                sel=rules['all'].to_numpy()
                # Nearest 50 gene controls on log midpoint distances to 3' end and average log signal.
                r=np.stack([np.log2(pos.dist_near+1),np.log2(pos.dist_far+1),far[:,np.r_[a,b]].mean(1),
                            near[:,np.r_[a,b]].mean(1)],axis=1)
                distance=((r-r[i])**2).sum(1)**.5
                order=np.argsort(np.where(sel,distance,np.inf))[:50]
                neighborhood=delta[order].mean(0)
                v=delta[i]
                residual=v-neighborhood
                obs.append(dict(measure=scale,age=band,gene=ent.gene,near=ent.near,far=ent.far,
                    near_ratio=2**dn[i],far_ratio=2**df[i],median_distance=np.median(distance[order]),
                    percentile=(d[order]<d[i]).mean(),background=2**d[order].mean(),
                    relative=2**(residual[a].mean()-residual[b].mean()),**contrast(v[a],v[b])))
            for g,p1,p2 in [('Cntnap2','1437782_at','1439750_at'),('Cntnap2','1437782_at','1422798_at'),
                            ('Nrxn3','1432931_at','1433788_at'),('Nrxn3','1438193_at','1433788_at'),
                            ('Nrxn3','1432931_at','1456137_at')]:
                r1=u.loc[key(p1,t)].to_numpy()
                r2=u.loc[key(p2,t)].to_numpy()
                d0=r1-r2
                direct.append(dict(measure=scale,age=band,gene=g,first=p1,second=p2,
                    first_ratio=2**(r1[a].mean()-r1[b].mean()),second_ratio=2**(r2[a].mean()-r2[b].mean()),
                    **contrast(d0[a],d0[b])))
        for name,mask in rules.items():
            if mask.sum()<3:continue
            v=delta[mask].mean(0)
            for label,vs in controls.items():
                support.append(dict(measure=scale,group=name,ctrl=label,
                    assoc_21=spearmanr(v,vs).statistic,assoc_18=spearmanr(v[:18],vs[:18]).statistic,
                    assoc_intensity=spearmanr(v,y.mean(0)).statistic))
            for i,tag in enumerate(TAGS):
                series.append(dict(measure=scale,group=name,tag=tag,centered_log=v[i]-v.mean(),
                                  actb5to3=2**controls['actb'][i],gapdh5to3=2**controls['gapdh'][i]))
    save(out,'position_measurements',obs)
    save(out,'position_summary',summaries)
    save(out,'position_libraries',series)
    save(out,'position_dependence',support)
    save(out,'position_within',direct)
if __name__=='__main__':
    assert __debug__ and len(sys.argv)==4
    run(*sys.argv[1:])
