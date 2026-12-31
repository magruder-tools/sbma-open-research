"""Sample omission, annotated autosomal subsets and exploratory geometric checks in GSE286003."""
import numpy as np
import pandas as pd
import itertools,gzip,sys,re
from collections import defaultdict
from scipy.spatial.distance import pdist,squareform
from scipy.stats import spearmanr
from source import save
from cord import definitions,prior_checked
from contrasts import program,contrast
from cord_audit import allsamples,named
from fig10 import HEAT,GENES

A='GSE261519'
B='GSE286003'
FOCUS=['WT','AR97Q','T']
EXTRA='Ar Rest Uts2 Uts2b Uts2r Calca Calcb Vip Mid1 Fam135b Prkg1 Arhgef4 Bcor Chat'.split()
def categories(folder,index):
    sets=defaultdict(set)
    with gzip.open(prior_checked(folder,'mouse.gene_sums.M023.gtf.gz'),'rt') as f:
        for s in f:
            r=re.search('gene_name "([^"]+)"',s)
            if r:sets[r.group(1)].add(s.split('\t',1)[0])
    auto={'chr'+str(i) for i in range(1,20)}
    tag=pd.Series(['autosomal' if len(sets[g])==1 and sets[g]<=auto else
                   'sex' if sets[g]&{'chrX','chrY'} else 'mito' if sets[g]&{'chrM'} else 'other' for g in index],index=index)
    c=pd.Index([g for g in index if sets[g]&{'chrX','chrY'}])
    assert {'Xist','Ddx3y','Uty','Eif2s3y','Kdm5d','Mid1'}<=set(c)
    return tag

def convert(raw,offset,scale,match):
    z=np.log2(raw+offset)
    # Estimate the typical sample offset without using group labels.
    v=z[match]
    dev=v.sub(v.mean(1),axis=0)
    if scale=='center':return z-dev.median(0)
    if scale=='TPM':return z
    if scale=='non_mito':
        frac=raw.loc[named(raw)['mitochondrial']].sum()/raw.sum()
        return z-np.log2(1-frac)
    if scale=='sd':
        x=z-dev.median(0)
        return x.div(x.std(1).clip(lower=.1),axis=0)
    raise KeyError(scale)

def distance(a,b):
    # Genes × mice. Expected group-mean noise contributes tr(Var)/n per arm.
    n=a.shape[1];m=b.shape[1]
    diff=a.mean(1)-b.mean(1)
    d2=(diff**2).mean()
    first=a.var(1,ddof=1).mean()
    second=b.var(1,ddof=1).mean()
    return dict(centroid_rms=d2**.5,sq_distance=d2,spread_numerator=first,spread_denominator=second,
                corrected_squared=d2-first/n-second/m)

def geometry(x,tag,result):
    # x includes the three arms of GSE286003, in that order.
    titles=['WT1','WT2','WT3','97Q1','97Q2','97Q3','T1','T2','T3']
    for f in [.5,.1,1]:
        for maskname,mask in [('all',tag.ne('')),('exclude_xy',tag.ne('sex')),('autosomes',tag.eq('autosomal'))]:
            seen=mask&(x.median(1)>=1)
            for unit in ['TPM','center','non_mito','sd']:
                z=convert(x,f,unit,seen).loc[seen].to_numpy()
                meta=dict(offset=f,scope=maskname,mode=unit,genes=len(z))
                u=z-z.mean(1,keepdims=True)
                gram=u.T @ u
                w,c=np.linalg.eigh(gram)
                frac=w[::-1]/w.sum()
                coord=c[:,::-1]*np.sqrt(np.maximum(0,w[::-1]))
                dist=squareform(pdist(z.T))/np.sqrt(len(z))
                for i,k in enumerate(titles):
                    result['hormone_geometry'].append(dict(**meta,sample=k,gsm=x.columns[i],
                      pc1=coord[i,0],pc2=coord[i,1],pc1_share=frac[0],pc2_share=frac[1],
                      radius=(sum(coord[i,:2]**2)/len(z))**.5,
                      distance_to_T_mean=(np.mean((z[:,i]-z[:,6:].mean(1))**2))**.5,
                      nearest=titles[np.argsort(dist[i])[1]],nearest_rms=np.sort(dist[i])[1],
                      mean_to_wt=dist[i,:3].mean(),mean_to_97q=dist[i,3:6].mean()))
                for drop in [None,6,7,8]:
                    use=[j for j in range(6,9) if j!=drop]
                    for k,a,b in [('T_WT',use,[0,1,2]),('T_97Q',use,[3,4,5]),('97Q_WT',[3,4,5],[0,1,2])]:
                        if drop is not None and k=='97Q_WT':continue
                        result['hormone_distance'].append(dict(**meta,contrast=k,omit=titles[drop] if drop else 'none',
                              **distance(z[:,a],z[:,b])))
def subset(source,x):
    p,_,_=definitions(source)
    keep=['six','context_motor','context_neuronal','context_cholinergic','context_peptide','context_progenitor',
          'marker_ol','neuron_control','myelin_control','Shared_core','Lumbar_clean','Brachial_clean']
    return dict(**{g:[g] for g in HEAT+EXTRA},maturation=HEAT,qPCR_genes=GENES,
      maturation_other=[g for g in HEAT if g not in GENES],
      **{k:[g for g in p[k] if g in x.index] for k in keep})

def omission(x,tag,sets,result):
    ok=(x.median(1)>=1)&tag.eq('autosomal')
    for f in [.5,.1,1]:
        for mode in ['TPM','center','non_mito']:
            z=convert(x,f,mode,ok)
            for k,gs in sets.items():
                vals=z.loc[gs].to_numpy()
                means=x.loc[gs].to_numpy()
                for name,idx,ctrl in [('T_WT',6,0),('T_97Q',6,3),('97Q_WT',3,0)]:
                    i,j=np.arange(idx,idx+3),np.arange(ctrl,ctrl+3)
                    a,b=vals[:,i],vals[:,j]
                    r=program(a,b)
                    def raw(v,w):
                        u=means[:,v].mean(1);t=means[:,w].mean(1)
                        if min(u.min(),t.min())<=0:return np.nan
                        return 2**np.mean(np.log2(u/t))
                    def omit(c,d):
                        return [2**(c[:,[p for p in range(3) if p!=ii]].mean()-d.mean()) for ii in range(3)]
                    q=omit(a,b)
                    m=1/np.array(omit(b,a))
                    res=dict(panel=k,contrast=name,offset=f,metric=mode,ratio_of_means_gm=raw(i,j),
                       raw_excluding_first=raw(i[1:],j),omit_num_1=q[0],omit_num_2=q[1],omit_num_3=q[2],
                       omit_den_1=m[0],omit_den_2=m[1],omit_den_3=m[2],
                       down_omit_num_1=(a[:,1:].mean(1)<b.mean(1)).sum(),**r)
                    assert abs(min(*q,*m)-r['omit_one_min'])<1e-7
                    result['hormone_effects_'+mode].append(res)
    for k in HEAT+EXTRA:
        for key,v in x.loc[k].items():
            result['hormone_tpm'].append(dict(gene=k,gsm=key,tpm=v))
def run(folder,other,source,out):
    meta,run,d=allsamples(folder,other)
    focus=meta.series.eq(B)&meta.group.isin(FOCUS)&meta.age.eq('P7')
    x=d.loc[:,focus]
    assert x.columns.tolist()==['GSM'+str(i) for i in range(8714717,8714726)]
    result=defaultdict(list)
    tag=categories(folder,x.index)
    for kind,q in x.groupby(tag):
        result['hormone_labels'].append(dict(label=kind,genes=len(q),median_ge1=(q.median(1)>=1).sum()))
    geometry(x,tag,result)
    omission(x,tag,subset(source,x),result)
    for k,v in result.items():save(out,k,v)
if __name__=='__main__':
    run(*sys.argv[1:])
