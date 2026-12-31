"""Direct and model-dependent contrasts in the 21-chip study. No daily effect assumed by default."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import openpyxl
from nuclei import checked,save
from cord_array import status,TAGS,groups,STAGE
from cord_panels import panels
from scan_dates import weights,design
from probe_choice import heat_assignment
from paired_positions import panels as position_sets

BOOK='41467_2026_70244_MOESM4_ESM.xlsx'
EXTRA='Mid1 Calca Calcb Vip Ucn Uts2 Uts2r Vgf Grin1 Gria1 Gabra2 Rest Ar Sox10 Pdgfra Mbp Mog Olig2 Apc Cldn11 B2m'.split()
def other(folder):
    w=openpyxl.load_workbook(checked(folder,BOOK),read_only=True,data_only=True)
    z=list(w['Suppl. Fig. 8'].values)
    w.close()
    genes=[row[3] for row in z[6:]]
    assert len(genes)==len(set(genes))==30 and 'Grin1' in genes
    return genes,z

def features(folder,cache,out):
    t,y,pre=status(cache)
    with np.load(Path(cache)/'full_summary.npz',allow_pickle=False) as z:
        raw=z['full'];exact=z['assigned']
    assert np.isfinite(exact[t.detected]).all()
    inferred=heat_assignment(out)
    plot=inferred.loc[inferred.fit_rank==1].set_index('gene').probe
    ps=panels(folder,cache,out)
    ps['neuropeptide5']=['Uts2','Calca','Calcb','Vip','Ucn']
    ps['P7_synaptic30']=other(folder)[0]
    position=pd.read_csv(Path(cache)/'position_pairs.csv')
    flags=position_sets(position,t,y,pre)
    rows=[]
    for label,q in [('submitted',y),('full',raw),('assigned',exact)]:
        base=pd.DataFrame(q[t.detected]).groupby(t.gene[t.detected].to_numpy()).median()
        checks={}
        for tag,names in ps.items():
            shared=sorted(set(names)&set(base.index))
            for k in shared:checks['gene',k]=base.loc[k].to_numpy()
            checks['panel',tag]=base.loc[shared].mean().to_numpy()
        for k in EXTRA:
            if k in base.index:checks['gene',k]=base.loc[k].to_numpy()
        idx=[]
        for g,p in plot.items():
            i=t.index[t.probe.eq(p)][0]
            assert t.loc[i,'detected']
            idx.append(i)
            checks['displayed',g]=q[i]
        checks['panel','displayed6']=q[idx].mean(0)
        checks['panel','six_vs_neuron']=checks['panel','six']-checks['panel','neuron_control']
        checks['panel','myelin_vs_neuron']=checks['panel','myelin_control']-checks['panel','neuron_control']
        for tag in ['all','adjacent','far3000','far3000_ideal']:
            z0=position[flags[tag]]
            d=q[z0.k_far]-q[z0.k_near]
            assert np.isfinite(d).all()
            checks['positional',tag]=d.mean(0)
        for (kind,k),v in checks.items():
            if kind=='gene' and k not in set(EXTRA+ps['six']+ps['P7_synaptic30']):continue
            assert len(v)==len(TAGS) and np.isfinite(v).all()
            if kind=='panel' and k in ps:n=len(set(ps[k])&set(base.index))
            elif kind=='positional':n=flags[k].sum()
            elif kind=='gene':n=(t.detected&t.gene.eq(k)).sum()
            elif kind=='displayed':n=1
            elif k=='displayed6':n=6
            else:n=None
            rows.append(dict(measure=label,kind=kind,key=k,n=n,**dict(zip(TAGS,v))))
    return pd.DataFrame(rows),t,y,pre,raw,exact

def stats(v,raw,adj,same):
    x=v[:18]
    result=dict(original=2**(x @ raw),model=2**(x @ adj),model_minus_original=x @ (adj-raw),
        matched_day=None,matched_97=None,matched_24=None,all_pairs_higher=None,all_pairs_lower=None,
        omit_one_each_low=None,omit_one_each_high=None)
    if same is not None:
        a=x[same>0];b=x[same<0]
        assert np.isclose(a.mean()-b.mean(),x @ adj)
        omit=(a.sum()-a[:,None])/(len(a)-1)-(b.sum()-b[None,:])/(len(b)-1)
        result.update(matched_day=2**(x @ same),matched_97=len(a),matched_24=len(b),
            all_pairs_higher=bool(a.min()>b.max()),all_pairs_lower=bool(a.max()<b.min()),
            omit_one_each_low=2**omit.min(),omit_one_each_high=2**omit.max())
    return result

def report(folder,cache,out):
    f=pd.read_csv(Path(out)/'scan_dates.csv')
    assert list(f.name)==TAGS
    y,t,m,pre,raw,exact=features(folder,cache,out)
    y.to_csv(Path(cache)/'day.tsv.gz',index=False,sep='\t')
    coef=weights(f)
    obs=[]
    for _,item in y.iterrows():
        for age,(r,b,same,c) in coef.items():
            v=item[TAGS].to_numpy(dtype=float)
            obs.append(dict(measure=item.measure,kind=item.kind,key=item.key,n=item.n,age=age,
                            **stats(v,r,b,same)))
    save(out,'date_contrasts',obs)
    pick=f.group.eq('24A')
    y1=[]
    for _,item in y[y.measure.eq('assigned')].iterrows():
        if item.kind not in ['positional','panel'] and item.key not in EXTRA:continue
        v=item[TAGS].to_numpy(dtype=float)
        first=v[:3];late=v[6:9];early=v[9:12]
        diff=early[0]-first.mean()+late[2]-late[:2].mean()
        assert np.isclose(diff,v[:18] @ coef['7-9'][1],atol=1e-12)
        y1.append(dict(kind=item.kind,key=item.key,early_single_vs_3=2**(early[0]-first.mean()),
                       late_short_single_vs_2=2**(late[2]-late[:2].mean()),product=2**diff))
    save(out,'date_bridge',y1)
    # Assess the other publication's plotted array values, using its own denominators.
    rest,supp=other(folder)
    rows=[]
    for col,tag in [(23,'P'),(26,'E'),(29,'P'),(32,'E')]:
        g=supp[4][col]
        assert g in ('Grin1','Gria1')
        src=np.array([r[col] for r in supp[5:11]],float)
        assert abs(src[:3].mean()-1)<1e-6
        a,b,w=groups(tag)
        for i in t.index[t.gene.eq(g)|t.platform.eq(g)]:
            for name,q in [('full',raw),('submitted',m),('assigned',exact)]:
                x=np.exp2(q[i,np.r_[b,a]])
                if not np.isfinite(x).all():continue
                z=x/x[:3].mean()
                rows.append(dict(gene=g,probe=t.probe[i],eligible=t.detected[i],age=STAGE[tag],measure=name,
                    original_mean=src[3:].mean(),from_chip=z[3:].mean(),mae=np.abs(z-src).mean(),
                    max_abs=np.abs(z-src).max()))
    save(out,'date_reuse',rows)
    prow=[]
    for i in t.index[t.gene.isin(EXTRA)|t.platform.isin(EXTRA)]:
        for measure,q in [('submitted',m),('full',raw),('assigned',exact)]:
            if not np.isfinite(q[i]).all() or (measure=='assigned' and not t.all_eligible[i]):continue
            for age,(r,b,same,c) in coef.items():
                prow.append(dict(measure=measure,probe=t.probe[i],gene=t.gene[i],label=t.platform[i],
                    best=t.unique_best[i],other=t.other_gene[i],ambiguous=t.ambiguous[i],
                    present=t.n_present[i],primary=t.detected[i],age=age,**stats(q[i],r,b,same)))
    save(out,'date_extra_probes',prow)
if __name__=='__main__':
    assert __debug__ and len(sys.argv)==4
    report(*sys.argv[1:])
