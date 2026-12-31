"""A specificity and level check for the projection across cell groups.
Hold out each tested reference gene. No coefficients are trained on the 20 outcomes.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
import sys
from nuclei import LIBS,WEEKS,CAND,checked,save
from effects import published
from references import reference
from transfer import eligible_controls,rates

def each(d,sets,ref,panel,cache,gate,mode='cell'):
    rows=[]
    for lib in LIBS:
        x,xc,n=rates(cache,lib,panel,'ol',mode)
        y,yc,m=rates(cache,lib,panel,gate,mode)
        # Summed scale, leaving a reference gene out when evaluating that gene itself.
        scale=(x[ref].sum()-x*ref)/(y[ref].sum()-y*ref)
        estimate=y*scale
        for k in ['top20','five','neuron_control','myelin_control','myelin_spinal','distal_long']:
            idx=sets[k]
            # Condition on 20 or more molecules in the target gate. Retain zeros in the source.
            ok=idx&(xc>=20)
            ratio=estimate[ok]/x[ok]
            rows.append(dict(lib=lib,panel=panel,source=gate,group=k,metric=mode,
                genes=idx.sum(),n=ok.sum(),within2=((ratio>=.5)&(ratio<=2)).sum(),
                median_ratio=np.median(ratio),frac_within2=np.mean((ratio>=.5)&(ratio<=2)),
                normalized_absolute_error=abs(estimate[ok]-x[ok]).sum()/x[ok].sum(),
                rank_correlation=spearmanr(estimate[ok],x[ok]).statistic))
    return rows

def relative(d,sets,cache,group,reference_set):
    """Simple within-gate log ratio of targeted to unrelated reference RNA."""
    rows=[]
    gates=['ol','immune','astro','neuron']
    for week in WEEKS:
        for gate in gates:
            a,c,n=rates(cache,'A'+str(week),'external',gate)
            b,f,m=rates(cache,'W'+str(week),'external',gate)
            loc=sets[reference_set].to_numpy()
            idx=sets[group].to_numpy()
            assert not np.any(loc&idx)
            numerator=a[idx].sum()/b[idx].sum()
            denominator=a[loc].sum()/b[loc].sum()
            rows.append(dict(age=week,gate=gate,group=group,reference=reference_set,fold=numerator,
                reference_fold=denominator,relative_fold=numerator/denominator,relative_log2=np.log2(numerator/denominator)))
    return rows

def check(folder,cache,out):
    d=reference(cache)
    sets=eligible_controls(folder,cache,out,d)
    primary=sets['neuron_control']
    rows=[]
    for panel in ['external','both']:
        for gate in ['immune','astro','neuron']:
            for mode in ['cell','pool']:
                rows.extend(each(d,sets,primary,panel,cache,gate,mode))
    r=pd.DataFrame(rows)
    save(out,'heldout',r)
    group=[]
    for (s,p,metric,group_name),t in r.groupby(['source','panel','metric','group']):
        group.append(dict(source=s,panel=p,metric=metric,group=group_name,
             gene_library_pairs=t.n.sum(),within2=t.within2.sum(),median_spearman=t.rank_correlation.median(),
             median_normalized_abs_error=t.normalized_absolute_error.median(),median_ratio=t.median_ratio.median()))
    save(out,'heldout_summary',group)
    rr=[]
    for group in ['top20','five']:
        for refname in ['neuron_control','three_sources','longer','distal_long']:
            rr.extend(relative(d,sets,cache,group,refname))
    save(out,'relative',rr)

if __name__=='__main__':
    assert __debug__ and len(sys.argv)==4
    check(*sys.argv[1:])
