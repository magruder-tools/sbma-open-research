"""Predefined reference contrasts plus an exploratory test of shared RNA levels.
No subtraction from the underlying data. No marker is assumed perfectly cell specific.
"""
from pathlib import Path
from functools import lru_cache
import numpy as np
import pandas as pd
import sys
from nuclei import LIBS,CAND,WEEKS,save
from effects import published,pooled,rho
from independent import nonoverlap
from references import reference

@lru_cache(4)
def external(cache,lib):
    with np.load(Path(cache)/(lib+'_external.npz'),allow_pickle=False) as f:return dict(f)

def eligible_controls(folder,cache,out,d):
    ban=nonoverlap(folder)
    new=pd.read_csv(Path(out)/'new_markers.csv')
    ban.update(new.gene)
    keep=d['unique']&~d.key.isin(ban)
    n=d.neuronal_reference.eq(True)&keep
    m=d.myelin_reference.eq(True)&keep
    signal=(d.tagged_median< -2)&(d.input_cpm>=2)&(d.sn_cpm_neurons>=2*d.sn_cpm_Oligos)&(d.sn_cpm_neurons>=1)
    distal=signal&keep&d.cortex_Neuron.notna()
    top=d.key.isin(published(folder)[6].key[:20])
    assert top.sum()==20
    return dict(top20=top,five=d.key.isin(CAND),neuron_control=n,myelin_control=m,three_sources=n&signal,
                longer=n&(d.span>200000),distal_long=distal&(d.span>500000),
                distal_other=distal&(d.span<=500000),cortex_spinal=distal&~n,
                myelin_spinal=keep&(d.tagged_median>1)&(d.sn_cpm_Oligos>2*d.sn_cpm_neurons)&(d.tagged_cpm>=2))

def rates(cache,lib,panel,gate,mode='cell'):
    x=pooled(cache,lib) if panel=='initial' else external(cache,lib)
    label=gate if panel=='initial' else panel+'_'+gate
    i=list(x['labels']).index(label)
    count=x['count'][:,i]
    unit=x['cell'][:,i]/x['weight'][i] if mode=='cell' else count/count.sum()
    return unit*1e4,count,x['weight'][i]

PANELS=['initial','external','strong','both']
GATES=['ol','immune','neuron','astro']
BASES=['neuron_control','three_sources','longer','distal_long']
def values(cache,lib,idx,gate,panel,mode):
    a,c,n=rates(cache,lib,panel,gate,mode)
    live=a[idx]
    return live,c[idx],n

def aggregate_check(folder,cache,out,d,sets):
    groups=[];record=[]
    for panel in PANELS:
        for gate in GATES:
            for week in WEEKS:
                for mode in ['cell','pool']:
                    a,ac,an=rates(cache,'A'+str(week),panel,gate,mode)
                    w,wc,wn=rates(cache,'W'+str(week),panel,gate,mode)
                    for name,e in sets.items():
                        b=(ac+wc>=50)&e
                        ps=5000/min(ac.sum(),wc.sum())
                        ll=np.log2((a[b]+ps)/(w[b]+ps))
                        assert a[e].sum()>0 and w[e].sum()>0
                        groups.append(dict(panel=panel,gate=gate,week=week,metric=mode,group=name,genes=e.sum(),
                            n_A=an,n_W=wn,rate_A=a[e].sum(),rate_W=w[e].sum(),log2_sum=np.log2(a[e].sum()/w[e].sum()),
                            expressed=b.sum(),up=(ll>0).sum(),median_log2=np.median(ll) if len(ll) else np.nan))
    data=pd.DataFrame(groups)
    primary=data[(data.panel=='external')&(data.metric=='cell')]
    for week in WEEKS:
        for group in ['top20','five','neuron_control','three_sources','myelin_control','longer','distal_long']:
            s=primary[(primary.week==week)&(primary.group==group)]
            record.append(dict(week=week,group=group,genes=s.genes.iloc[0],**s.set_index('gate').log2_sum.to_dict()))
    save(out,'reference_sets',record)
    for metric in ['cell','pool']:
        save(out,'gate_checks_'+metric,data[data.metric==metric])
    return data

def transfer(folder,cache,out,d,sets):
    # Prediction for each oligodendrocyte value uses another compartment's target
    # and the ratio of reference amounts in the two compartments. No model fitted.
    tabs=[];singles=[];bylib=[]
    for panel in PANELS:
        for gate in ['immune','astro','neuron']:
            for week in WEEKS:
                for mode in ['cell','pool']:
                    arr={}
                    for arm in ['A','W']:
                        lib=arm+str(week)
                        a,c,n=rates(cache,lib,panel,'ol',mode)
                        b,f,y=rates(cache,lib,panel,gate,mode)
                        arr[arm]=(a,b)
                    for refname in BASES:
                        ref=sets[refname]
                        scales={k:t[0][ref].sum()/t[1][ref].sum() for k,t in arr.items()}
                        for label in ['top20','five']:
                            target=sets[label].to_numpy()
                            ol={k:t[0][target] for k,t in arr.items()}
                            pred={k:t[1][target]*scales[k] for k,t in arr.items()}
                            obs_change=np.log2(ol['A'].sum()/ol['W'].sum())
                            shared=np.log2(pred['A'].sum()/pred['W'].sum())
                            fitA=pred['A'].sum()/ol['A'].sum()
                            fitW=pred['W'].sum()/ol['W'].sum()
                            leave=[]
                            for i in range(target.sum()):
                                keep=np.arange(target.sum())!=i
                                leave.append(np.log2(ol['A'][keep].sum()/ol['W'][keep].sum())-
                                             np.log2(pred['A'][keep].sum()/pred['W'][keep].sum()))
                            tabs.append(dict(panel=panel,source=gate,week=week,metric=mode,control=refname,
                                target=label,observed=obs_change,projected=shared,excess=obs_change-shared,
                                level_ratio_A=fitA,level_ratio_W=fitW,omit_min=min(leave),omit_max=max(leave)))
                            if mode=='cell' and panel=='external' and label=='top20' and gate=='immune':
                                for k in ['A','W']:
                                    lo=ol[k];p=pred[k]
                                    bylib.append(dict(lib=k+str(week),control=refname,scale=scales[k],
                                        measured=lo.sum(),projected=p.sum(),ratio=p.sum()/lo.sum(),
                                        spearman=rho(pd.Series(lo),pd.Series(p)),within2=((lo/2<=p)&(lo*2>=p)).sum()))
                                for i,g in enumerate(d.key[target]):
                                    obs=np.log2(ol['A'][i]/ol['W'][i])
                                    proj=np.log2(pred['A'][i]/pred['W'][i])
                                    singles.append(dict(gene=g,week=week,control=refname,obs=obs,projected=proj,excess=obs-proj,
                                        level_ratio_A=pred['A'][i]/ol['A'][i],level_ratio_W=pred['W'][i]/ol['W'][i]))
    data=pd.DataFrame(tabs)
    for metric in ['cell','pool']:
        save(out,'transfer_'+metric,data[data.metric==metric])
    save(out,'transfer_genes',singles)
    save(out,'transfer_libraries',bylib)

def main(folder,cache,out):
    d=reference(cache)
    s=eligible_controls(folder,cache,out,d)
    print('Reference sizes',[(k,i.sum()) for k,i in s.items()],flush=True)
    aggregate_check(folder,cache,out,d,s)
    transfer(folder,cache,out,d,s)

if __name__=='__main__':
    assert __debug__ and len(sys.argv)==4
    main(*sys.argv[1:])
