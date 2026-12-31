"""External control sets and cell definitions excluding the full initial panel."""
import numpy as np
import pandas as pd
from pathlib import Path
import sys
from nuclei import LIBS,WEEKS,CAND,features,restore,save,select
from effects import published
from cells import GROUPS,EXTRA,mark,aggregate
from references import reference

NAMES={'neuron':'neurons','ol':'Oligos','precursor':'OPC','astro':'astrocytes','immune':'microglia'}
COR={'neuron':'Neuron','ol':'MO','precursor':'OPC','astro':'Astrocyte','immune':'Microglia'}

def nonoverlap(folder):
    return set(published(folder)[6].key[:20]) | set(' '.join([*GROUPS.values(),*EXTRA.values()]).split())

def identify(folder,d):
    """Markers ranked jointly by cross-tissue specificity and spinal detection."""
    ban=nonoverlap(folder)
    cx=pd.DataFrame({k:d['cortex_'+v] for k,v in COR.items()})
    cx['ol']=np.maximum(cx.ol,d.cortex_NFO)
    sn=pd.DataFrame({k:d['sn_pct_'+v] for k,v in NAMES.items()})
    result={}
    rows=[]
    for k in cx:
        a=np.log2((cx[k]+.1)/(cx.drop(columns=k).max(axis=1)+.1))
        b=np.log2((sn[k]+.01)/(sn.drop(columns=k).max(axis=1)+.01))
        # Give both references a say. Exclude zero coverage or genes assigned to another class.
        ok=(a>0)&(b>0)&(cx[k]>=1)&(sn[k]>=.01)&~d.key.isin(ban)&d['unique']
        score=(a.clip(upper=4)*b.clip(upper=4)*np.sqrt(sn[k])*np.log2(1+cx[k]))
        ii=score[ok].nlargest(30).index
        result[k]=ii.to_numpy()
        print('External panel',k,len(ii),'of',ok.sum(),flush=True)
        for j in ii:
            rows.append(dict(group=k,gene=d.key[j],spinal_detect=sn[k][j],cortical_fpkm=cx[k][j],
                             spinal_specificity=b[j],cortical_specificity=a[j]))
    assert len(np.unique(np.concatenate(list(result.values()))))==sum(map(len,result.values()))
    return result,rows

def assign(mat,columns):
    sums={}
    for label,idx in columns.items():
        sums[label]=np.sum(mat[:,idx].toarray()>0,axis=1)
    q=pd.DataFrame(sums)
    # Only compare equally sized panels, and include a margin to test specificity.
    assert len(set(len(idx) for idx in columns.values()))==1
    v=np.sort(q.to_numpy(),axis=1)
    winner=q.idxmax(axis=1)
    std=winner.where((v[:,-1]>=3)&(v[:,-1]>v[:,-2]),'other')
    strong=winner.where((v[:,-1]>=5)&(v[:,-1]-v[:,-2]>=3),'other')
    return std,strong

def rerun(folder,cache,out):
    d=reference(cache)
    f=features(folder)
    assert (d.id==f.id).all()
    ind,rows=identify(folder,d)
    size=min(map(len,ind.values()))
    assert size>=8
    ind={k:v[:size] for k,v in ind.items()}
    table=pd.DataFrame(rows)
    table['used']=table.groupby('group').cumcount()<size
    save(out,'new_markers',table)
    quality=[];counts=[]
    for lib in LIBS:
        x=restore(cache,lib)
        use=select(x,f.gene.to_numpy())[0]
        y=x[use]
        del x
        old=mark(y,f)
        std,strong=assign(y,ind)
        gates={}
        for name in ['ol','neuron','astro','immune']:
            for rule,z in [('external',std==name),('strong',strong==name),('both',(std==name)&(old.assigned==name))]:
                pos=z.to_numpy()
                counts.append(dict(lib=lib,gate=name,rule=rule,n=pos.sum(),initial=(old.assigned==name).sum(),
                    also_initial=(pos&(old.assigned==name)).sum(),original_ol=old.ol[pos].mean(),
                    original_neuron=old.neuron[pos].mean(),original_astro=old.astro[pos].mean(),
                    original_immune=old.immune[pos].mean(),original_myelin=old.myelin[pos].mean()))
                gates[rule+'_'+name]=pos.astype(float)
        q=pd.DataFrame(gates)
        print(lib,q.sum().to_numpy().astype(int),flush=True)
        count,cell,detect=aggregate(y,q)
        np.savez_compressed(Path(cache)/(lib+'_external.npz'),labels=q.columns.to_numpy(str),
            weight=q.sum().to_numpy(float),count=count,cell=cell,detect=detect)
    save(out,'new_gates',counts)

if __name__=='__main__':
    assert __debug__ and len(sys.argv)==4
    rerun(*sys.argv[1:])
