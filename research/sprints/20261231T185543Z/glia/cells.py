"""Descriptive marker gates, coarsened exact weighting and transcript summaries.
None of the five candidate genes or six-week top 20 genes enter the marker gates.
"""
import numpy as np
import pandas as pd
import sys
from pathlib import Path
from nuclei import LIBS,WEEKS,CAND,features,annotation,save,restore,select,reference_counts
GROUPS={
    'ol':'Mog Mobp Mag Opalin Ermn Cnp Mal Gjc2 Myrf Aspa',
    'neuron':'Rbfox3 Snap25 Syp Syt1 Tubb3 Elavl3 Map2 Stmn2 Slc17a6 Gad1',
    'astro':'Slc1a2 Slc1a3 Aqp4 Aldoc Gfap Gja1 Acsl6 Glul Ndrg2 Gpr37l1',
    'precursor':'Pdgfra Cspg4 Sox6 Tnr Vcan C1ql1 Neu4 Gpr17 Bmp4 Bcas1',
    'immune':'P2ry12 Cx3cr1 Aif1 C1qa C1qb C1qc Tmem119 Tyrobp Hexb Trem2'}
EXTRA={
    'lineage':'Sox10 Olig1 Olig2 Nkx2-2 Sox8',
    'myelin':'Mbp Plp1 Cldn11 Ugt8a Fa2h',
    'immature':'Enpp6 Tcf7l2 Itpr2 Bcas1 Gpr17',
    'inhibitory':'Slc6a1 Gad2 Slc6a5 Slc32a1 Gad1',
    'excitatory':'Slc17a6 Slc17a7 Slc17a8',
    'neuronal_extra':'Celf4 Rbfox2 Grin1 Nefm Rims1 Slc12a5',
    'ribosomal':'Rplp0 Rpl13a Rps18 Rps27a Rplp1'}
def markers(names,panel):
    result=[]
    for g in panel.split():
        ii=np.flatnonzero(names==g)
        if len(ii)!=1:raise KeyError(g)
        result.append(ii[0])
    return np.asarray(result)

def mark(y,features):
    names=features.key.to_numpy()
    stats={}
    for k,genes in {**GROUPS,**EXTRA}.items():
        cols=markers(names,genes)
        v=y[:,cols].toarray()
        stats[k]=(v>0).sum(1)
        stats['umi_'+k]=v.sum(1)
    scores=pd.DataFrame(stats)
    cnt=scores[list(GROUPS)].to_numpy()
    bc=np.sort(cnt,axis=1)
    good=(bc[:,-1]>=3)&(bc[:,-1]>bc[:,-2])
    scores['assigned']=np.where(good,np.array(list(GROUPS))[cnt.argmax(axis=1)],'other')
    return scores

def per_cell(folder,cache,lib,feat):
    mat=restore(cache,lib)
    use,k,n,total,mt=select(mat,feat.gene.to_numpy())
    s=mark(mat,feat)
    for col,v in [('UMI',total),('features',n),('mt_pct',100*mt/total),('qc',use)]:
        s[col]=v
    s['alternate']=select(mat,feat.gene.to_numpy(),top=5000)[0]
    s['lib']=lib
    s['mature_score']=np.log2((s.umi_myelin+1)/(s.umi_immature+1))
    s['neuron_frac']=100*s.umi_neuron/s.UMI
    s['myelin_frac']=100*s.umi_myelin/s.UMI
    # Control genes are included in the counts, even if not retained by Seurat.
    s['raw_umi']=np.asarray(mat.sum(axis=1)).ravel()
    return s

def grouped(s):
    ol=s.qc&(s.assigned=='ol')
    threshold=s.myelin_frac.where(ol).groupby(s.lib.str[1:]).transform("median")
    return {**{k:(s.qc&(s.assigned==k)) for k in GROUPS},
        'ol_no_neuron':ol&(s.neuron==0),
        'ol_strict':ol&(s.ol>=5)&(s.neuron==0)&(s.lineage>=1)&(s.precursor<=1),
        'ol_alt':s.qc&(s.lineage>=2)&(s.myelin>=3)&(s.neuron<=1)&(s.precursor<=1),
        'ol_relaxed':s.alternate&(s.assigned=='ol'),
        'ol_high_myelin':ol&(s.myelin_frac>=threshold),
        'ol_low_myelin':ol&(s.myelin_frac<threshold),
        'inhibitory':s.qc&(s.assigned=='neuron')&(s.inhibitory>=1)&(s.excitatory==0),
        'excitatory':s.qc&(s.assigned=='neuron')&(s.inhibitory==0)&(s.excitatory>=1)}

def balanced(s,age,subset,mode):
    """Identical total weight by group in every retained covariate cell."""
    take=s.lib.isin(['A'+str(age),'W'+str(age)])&subset
    t=s.loc[take].copy()
    t['side']=t.lib.str[0]
    t['depth']=np.floor(np.log2(t.UMI)*5)
    t['complexity']=np.floor(t.features/150)
    keys=['depth','complexity']
    if mode=='state':
        t['new']=np.minimum(t.immature,2)
        t['myelin_bin']=np.floor(np.log2(t.myelin_frac+.25))
        t['neur']=np.minimum(t.neuron,1)
        keys.extend(['new','myelin_bin','neur'])
    m=t.groupby(keys+['side']).size().unstack('side',fill_value=0)
    h=m.min(axis=1)
    weights=m.rdiv(h,axis=0).fillna(0).stack(future_stack=True)
    v=t.set_index(keys+['side']).index.map(weights)
    w=pd.Series(0.,index=s.index)
    w[t.index]=v.to_numpy(float)
    assert abs(w[s.lib.str[0]=='A'].sum()-w[s.lib.str[0]=='W'].sum())<1e-6
    return w

def generate_weights(s):
    masks=grouped(s)
    w={k:v.astype(float) for k,v in masks.items()}
    for label,ctrl in [('ol','depth'),('ol','state'),('ol_no_neuron','depth'),('neuron','depth'),('astro','depth')]:
        w[label+'_'+ctrl]=sum(balanced(s,a,masks[label],ctrl) for a in WEEKS)
    return pd.DataFrame(w)

def summarize(s,w,lib,fig):
    fields=['UMI','features','mt_pct','ol','neuron','precursor','lineage','myelin','immature','myelin_frac','neuron_frac','neuronal_extra','mature_score']
    rows=[]
    for label in w:
        v=w[label].to_numpy(float)
        r=dict(lib=lib,gate=label,n=(v>0).sum(),weight=v.sum(),paper_OL=fig[lib][1])
        if not v.sum():raise ValueError((lib,label))
        for name in fields:
            r[name]=np.average(s[name],weights=v)
        rows.append(r)
    return rows

def aggregate(mat,weights):
    # Each nucleus can contribute to more than one diagnostic.
    w=weights.to_numpy(float)
    count=mat.T @ w
    depth=np.asarray(mat.sum(axis=1)).ravel()
    cell=mat.T @ (w/depth[:,None])
    present=mat.copy()
    present.data[:]=1
    detect=present.T @ w
    assert np.allclose(count.sum(axis=0),w.T @ depth)
    assert np.allclose(cell.sum(axis=0),w.sum(axis=0))
    return count,cell,detect

def process(folder,cache,out):
    feat=features(folder)
    fig=reference_counts(folder)
    s=pd.concat([per_cell(folder,cache,k,feat) for k in LIBS],ignore_index=True)
    w=generate_weights(s)
    rows=[]
    for lib in LIBS:
        sub=s.lib==lib
        rows.extend(summarize(s[sub],w[sub],lib,fig))
        print(lib,fig[lib][1],(w[sub]>0).sum().iloc[:9].tolist(),flush=True)
        mat=restore(cache,lib)
        count,cell,detect=aggregate(mat,w[sub])
        np.savez_compressed(Path(cache)/(lib+'_bygate.npz'),labels=w.columns.to_numpy(str),
            weight=w[sub].sum().to_numpy(float),count=count,cell=cell,detect=detect)
        del mat
    save(out,'gates',rows)

if __name__=='__main__':
    assert __debug__ and len(sys.argv)==4
    process(*sys.argv[1:])
