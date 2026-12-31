"""Temporal and normalizer checks for the six genes in Supplemental Figure 10."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from array_signals import TAGS
from chip_reader import polish
from platform_check import SIX
from nuclei import save
from cord_panels import panels,contrast
STAGE={'P':'7-9','E':'10-12','A':'13-15'}

def groups(stage):
    f=lambda prefix:np.flatnonzero([k.startswith(prefix+stage) for k in TAGS])
    return f('97'),f('24'),TAGS.index('W'+stage)

def status(cache):
    t=pd.read_csv(Path(cache)/'chip_assignment.tsv.gz',sep='\t',keep_default_na=False)
    t['start']=t.oligos.cumsum()-t.oligos
    with np.load(Path(cache)/'array.npz',allow_pickle=False) as f:
        assert list(f['tags'])==TAGS
        k=pd.Index(f['probes']).get_indexer(t.probe)
        assert k.min()>=0 and len(set(k))==len(t)
        y=f['lf'][k];present=f['present'][k]
    t['n_present']=present[:,:18].sum(1)
    t['first_present']=present[:,np.r_[0:3,9:12]].sum(1)
    d=t[t.eligible].groupby('gene').gene_id.nunique()
    ok=t.eligible & t.gene.isin(d[d==1].index)
    t['all_eligible']=ok
    t['detected']=ok & (t.n_present>=9)
    t['labeled']=t.detected & t.gene.eq(t.platform)
    t['early']=ok & (t.first_present>=3)
    t['every_probe']=t.detected & t.unique_best.eq(t.oligos)
    return t,y,present

def signals(cache,t,y):
    b=np.load(Path(cache)/'chip_best.npy',allow_pickle=False)
    assert len(b)==496468 and (t.start+t.oligos).max()<=len(b)
    yield 'submitted',y
    for name in ['adjusted','uncorrected']:
        x=np.load(Path(cache)/('chip_'+name+'.npy'),allow_pickle=False,mmap_mode='r')
        v=np.full_like(y,np.nan)
        for k,r in t.iterrows():
            s=slice(r.start,r.start+r.oligos)
            m=b[s]
            assert m.sum()==r.unique_best
            if sum(m)>=3:v[k]=polish(x[s][m].astype(float))
        yield name,v

def run(folder,cache,out):
    p=panels(folder,cache,out)
    select=set().union(*p.values())|{'Uts2','B2m','Gapdh'}
    t,y,pres=status(cache)
    use=t.gene.isin(select)|t.platform.isin(SIX)
    t=t[use].reset_index(drop=True)
    ref=pres[use]
    values=y[use]
    print('sets',len(t),'primary',t.detected.sum(),flush=True)
    rows=[];targets=[];summary=[];hist=[];checks=[]
    for measure,x in signals(cache,t,values):
        print(measure,flush=True)
        for i in t.index[t.gene.isin(SIX)|t.platform.isin(SIX)|t.gene.isin(['Uts2','B2m'])]:
            for age,label in STAGE.items():
                a,b,w=groups(age)
                hit=t.loc[i]
                v=x[i]
                if not np.isfinite(v).all():continue
                targets.append(dict(measure=measure,gene=hit.gene,probe=hit.probe,
                    labeled=hit.platform==hit.gene,eligible=hit.all_eligible,primary=hit.detected,
                    n_present=hit.n_present,age=label,present97=ref[i,a].sum(),present24=ref[i,b].sum(),
                    ratio_vs_WT=2**(v[a].mean()-v[w]),**contrast(v[a],v[b])))
                if hit.gene in SIX and age=='P':
                    # Only relative values. Probe-specific 24Q is the reference.
                    hist.append(dict(measure=measure,gene=hit.gene,probe=hit.probe,primary=hit.detected,
                         **dict(zip(['q24_1','q24_2','q24_3','q97_1','q97_2','q97_3'],
                                    np.exp2(v[np.r_[b,a]]-v[b].mean())))))
        for rule in ['detected','all_eligible','labeled','early','every_probe']:
            mask=t[rule]
            g=pd.DataFrame(x[mask]).groupby(t.gene[mask].to_numpy()).median()
            assert np.isfinite(g.to_numpy()).all()
            means={}
            sets={}
            for tag,names in p.items():
                included=sorted(set(names)&set(g.index))
                sets[tag]=included
                if not included:continue
                means[tag]=g.loc[included].to_numpy().mean(0)
                if measure=='submitted' and rule=='detected':
                    checks.extend(dict(panel=tag,gene=k,probes=(mask&t.gene.eq(k)).sum()) for k in included)
            for name in SIX+['Uts2','Sox10','Olig2','Apc','Mog','Pdgfra','B2m']:
                if name not in g.index:continue
                v=g.loc[name].to_numpy()
                for age,label in STAGE.items():
                    a,b,w=groups(age)
                    rows.append(dict(measure=measure,rule=rule,age=label,gene=name,
                        probes=(mask&t.gene.eq(name)).sum(),ratio_vs_WT=2**(v[a].mean()-v[w]),
                        **contrast(v[a],v[b])))
            for tag,v in means.items():
                for age,label in STAGE.items():
                    a,b,w=groups(age)
                    diffs=g.loc[sets[tag]].to_numpy()
                    up=(diffs[:,a].mean(1)>diffs[:,b].mean(1)).sum()
                    for base in (['none','neuron_control','myelin_control'] if tag in ['six','ion','synaptic','top20','other_top'] else ['none']):
                        z=v if base=='none' else v-means[base]
                        summary.append(dict(measure=measure,rule=rule,age=label,group=tag,n=len(sets[tag]),
                            up_before_reference=up,reference=base,ratio_vs_WT=2**(z[a].mean()-z[w]),
                            **contrast(z[a],z[b])))
    test=pd.DataFrame(targets)
    u=test.loc[test.gene.eq('Uts2')&test.measure.eq('adjusted'),'ratio'].to_numpy()
    assert np.allclose(u,[3.70,2.69,4.82],atol=.006)
    save(out,'chip_results',targets)
    save(out,'chip_first',hist)
    save(out,'cord_ages',rows)
    save(out,'cord_panels',summary)
    save(out,'cord_members',checks)

if __name__=='__main__':
    assert __debug__ and len(sys.argv)==4
    run(*sys.argv[1:])
