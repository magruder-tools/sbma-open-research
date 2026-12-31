"""Leave out animals, clusters and the initiating gene in the day-seven Hox comparison."""
from pathlib import Path
import numpy as np
import pandas as pd
import sys
from axis import weights,deletions
from segment import control_splits,arms
from source import save

def run(out):
    out=Path(out)
    d=pd.read_csv(out/'segment_loci.csv')
    v={k:sorted(set(r.gsm)) for k,r in d.groupby('arm')}
    for k,names in v.items():
        assert names==list(d[d.arm==k].gsm.drop_duplicates())
    t=arms(v)
    g=pd.read_csv(out/'segment_Hox.csv',index_col='gene')
    assert len(g)==39
    tab=[];samples=[];splits=[]
    for calc,m in [('base',.5),('small',.1),('one',1)]:
        a=np.log2(d.pivot(index='gene',columns='gsm',values='tpm').loc[g.index]+m)
        for label,f in [('all',g.index),('eligible',g.index[g.eligible]),('no5',g.index[g.eligible&(g.index!='Hoxa5')])]:
            for drop in ['none','a','b','c','d']:
                j=f[~f.str.startswith('Hox'+drop)]
                high=j[g.loc[j,'paralog'].between(3,5)];low=j[g.loc[j,'paralog'].between(9,11)]
                if not len(high) or not len(low):continue
                z=(a.loc[high].mean()-a.loc[low].mean())/2
                key=dict(method=calc,subset=label,cluster_removed=drop)
                if drop=='none' and calc=='base':
                    for arm,s in v.items():
                        for gsm in s:samples.append(dict(**key,arm=arm,gsm=gsm,score=z[gsm]))
                for arm,s in t.items():
                    u=z[s].to_numpy()
                    w=weights(6) @ u
                    e=deletions(6)[1:] @ u
                    tab.append(dict(**key,arm=arm,high=len(high),low=len(low),score=w[0],
                         n_lower=(w<=w[0]+1.e-9).sum(),n_relabels=len(w),omit_min=e.min(),omit_max=e.max(),
                         lower_pairs=(u[:3,None]<u[None,3:]).sum(),separation=u[:3].max()-u[3:].min()))
                for i,x,y in control_splits(z[t['Rest4']].to_numpy(),z[t['Rest3']].to_numpy()):
                    splits.append(dict(**key,Rest4_control=i,Rest4=x,Rest3=y,pair_mean=(x+y)/2))
    for name,rows in [('hox_influence',tab),('hox_scores',samples),('hox_splits',splits)]:
        save(out,name,rows)
    print(pd.DataFrame(tab).query("method=='base' and subset=='no5' and cluster_removed=='none'").round(3).to_string(index=False))
if __name__=='__main__':run(*sys.argv[1:])
