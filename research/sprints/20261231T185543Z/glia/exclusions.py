"""Quantify sensitivity to an unexplained aggregate discrepancy in the W13 pool.
The order-statistic bounds condition on fixed gates. They do not recover the study labels.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from nuclei import LIBS,features,restore,save,CAND
from effects import published
from cells import per_cell,grouped

# Manual transcription of Supplementary Figure 1C in Iida et al., PDF p.2.
PAPER={'A3':6943,'A6':6571,'A9':7584,'A13':6285,'W3':4835,'W6':7294,'W9':6618,'W13':8326}

def flow(out):
    q=pd.read_csv(Path(out)/'quality.csv')
    q['figure_S1C']=q.lib.map(PAPER)
    q['excess']=q.strict_QC-q.figure_S1C
    assert q.figure_S1C.sum()==54456
    assert q.excess.tolist()==[0]*7+[1312]
    save(out,'flow',q[['lib','cells','strict_QC','figure_S1C','excess','paper_Fig1C','paper_OL']])
    return q.excess.sum(),q.iloc[7].strict_QC

def exclusions(folder,cache,out):
    miss,total=flow(out)
    feat=features(folder)
    ol=[]
    top=published(folder)[6].key[:20].tolist()
    genes=feat.key[feat.key.isin(top)]
    assert len(genes)==20
    for arm in 'AW':
        lib=arm+'13'
        s=per_cell(folder,cache,lib,feat)
        keep=grouped(s)['ol']
        x=restore(cache,lib)
        v=x[keep.to_numpy()][:,genes.index].toarray()
        y=pd.DataFrame(1e4*v/s.raw_umi[keep].to_numpy()[:,None],columns=genes.tolist())
        y['sum_top20']=y.sum(axis=1)
        y['sum_candidates']=y[CAND].sum(axis=1)
        ol.append(y)
        del x
    a,w=ol
    rows=[]
    for label,k in [('none',0),('proportional',int(np.ceil(miss*len(w)/total))),('all_excess_in_OL',miss)]:
        ratio=1-k/len(w)
        for g in a:
            vals=np.sort(w[g].to_numpy())
            assert k<len(vals)
            low,high=vals[:len(w)-k].mean(),vals[k:].mean()
            av=a[g].mean()
            # Per-gene bounds may require different subsets. The two sum rows
            # impose one common removal set across all genes in each score.
            assert low<=w[g].mean()+1e-10<=high+1e-9
            rows.append(dict(scenario=label,removed=k,remaining=len(w)-k,gene=g,
                A_mean=av,W_mean=vals.mean(),W_min=low,W_max=high,
                log2_low=np.log2(av/high),log2_high=np.log2(av/low),
                decline_for_all_sets=av<low))
    save(out,'exclusions',rows)

if __name__=='__main__':
    assert __debug__ and len(sys.argv)==4
    exclusions(*sys.argv[1:])
