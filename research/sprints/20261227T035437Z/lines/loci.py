"""Annotation-aware stress test for the two rows recurrent in four rotations.
Pooling changes the question. Sums are of assigned counts under fixed size factors.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from source import matrix,normalizations,reported,mapping,publish
from contrasts import assess,collapse
from stability import literal,OBS

a='PLA2G4B'
b='JMJD7-PLA2G4B'
c='JMJD7'
d='GASK1B-AS1'
e='GASK1B'
features=[(a,),(b,),(c,),(a,b),(a,b,c),(d,),(e,),(d,e)]


def run(cache,out):
    x,meta,names=matrix(cache)
    t,pub=reported(cache)
    ids,amb=mapping(names,[a,b,c,d,e])
    assert not amb
    assert list(ids.values())==['ENSG00000243708','ENSG00000168970','ENSG00000243789','ENSG00000248429','ENSG00000164125']
    def agg(q):
        return pd.DataFrame({'+'.join(g):q.loc[[ids[k] for k in g]].sum(axis=0) for g in features}).T
    raw=agg(x)
    panel=raw.T.groupby([meta.line,meta.drug]).mean()
    cov=(raw.T.groupby(meta.line).mean().T.to_numpy()>=10)
    result=[]
    for method,z in normalizations(x):
        q=agg(z)
        for off in ([.5,.1,1] if method=='MR' else [.01,.1,.5]):
            v=collapse(q,meta,offset=off)
            for i,name in enumerate(q.index):
                y=v[i:i+1]
                chosen,stats=literal(y,cov[i:i+1],OBS)
                f=assess(y,[1 if y[0,2:,0].mean()>=y[0,:2,0].mean() else -1])
                result.append(dict(method=method,offset=off,component=name,
                   in_table1=name in t.index,in_table2=name in pub.index,
                   any_arm_below_10=bool(panel[name].min()<10),
                   passes_mean_10_by_line=cov[i].all(),discoveries=sum(x['selected'] for x in stats),
                   joint_passes=sum(x['joint'] for x in stats),all_four=chosen[0],
                   **{k:f[k][0] for k in ['vehicle_gap','case_shift','control_shift',
                              'shift_difference','case_vs_unexposed','case_vs_exposed','rule']}))
    df=pd.DataFrame(result)
    publish(df,out,'locus_summary')
    print(df.head(len(features)).drop(columns=['method','offset','passes_mean_10_by_line','all_four']).round(3).to_string(index=False))


if __name__=='__main__':
    if not __debug__:raise ValueError('Keep assertions enabled')
    run(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).with_name('results'))
