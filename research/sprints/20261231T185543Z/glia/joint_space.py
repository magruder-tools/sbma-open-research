"""Common, pre-outcome annotation and abundance features for two human studies."""
import sys,re,gzip,itertools
from pathlib import Path
import numpy as np
import pandas as pd
from nuclei import checked,save
from ipsc_load import ANNOT,load,AR,MID
from second import SYM,SETS
from spinal_reference import reference,TYPES

TARGETS=SETS['six']+['MID1','AR']
PAIR=['KCNIP4','NRXN3']

def symbols(folder,file):
    rows=[]
    with gzip.open(checked(folder,file),'rt') as f:
        for line in f:
            if line.startswith('#'):continue
            r=line.split('\t')
            if r[2]!='gene':continue
            d=dict(re.findall(r'(\w+) "([^"]+)"',r[-1]))
            rows.append((d['gene_id'],d.get('gene_name',''),d['gene_biotype'],r[0],int(r[4])-int(r[3])+1))
    a=pd.DataFrame(rows,columns=['id','key','biotype','chrom','span'])
    use=a.key.ne('')&~a.key.duplicated(keep=False)&~a.id.duplicated(keep=False)&a.biotype.eq('protein_coding')
    return a[use].set_index('id')

def build(folder,cache,out):
    cache=Path(cache)
    base,u,s,tx=load(cache)
    b=pd.read_csv(cache/'second.tsv.gz',sep='\t',index_col=0,keep_default_na=False)
    assert b.index.is_unique and len(b.columns)==16
    a82=symbols(folder,ANNOT)
    a96=symbols(folder,SYM)
    k=a82.join(a96,lsuffix='_1',rsuffix='_2',how='inner')
    req=k.key_1.eq(k.key_2)&k.chrom_1.eq(k.chrom_2)
    d=k[req&k.index.isin(base.index)&k.key_1.isin(b.index)].copy()
    d['key']=d.key_1
    # Retain only symbols which are themselves unique labels in the first study.
    f=base[~base.Name.duplicated(keep=False)].Name
    d=d[f.reindex(d.index).eq(d.key)].copy()
    assert d.key.is_unique
    print('shared',len(d),'missing',sorted(set(TARGETS)-set(d.key)),flush=True)
    assert set(TARGETS).issubset(d.key) and d.loc[MID,'key']=='MID1'
    d['gene']=base.loc[d.index,'Gene length']
    d['exon']=base.loc[d.index,'Exon length']
    d['n_exons']=base.loc[d.index,'Exons']
    ii=base.index.get_indexer(d.index)
    assert min(ii)>=0
    x=u['tpm'][ii]
    y=b.loc[d.key].to_numpy()
    d['first']=np.median(x,axis=1)
    d['second']=np.median(y,axis=1)
    d['junction']=np.median(u['tj'][ii],axis=1)
    d['min_exon']=u['te'][ii].min(1)
    d['min_second']=y.min(1)
    d['first_avg']=np.log2(x+.5).mean(1)
    d['second_avg']=np.log2(y+1).mean(1)
    d['main']=(d['first']>=.5)&(d['second']>=10)&(d['n_exons']>0)
    d['strong']=d.main&(d.min_exon>=10)&(d.min_second>=10)&(d.junction>=10)
    # Neuron/glia contrast excludes the separately disputed motor cluster.
    lab,cpm,mu,pos,n=reference(cache)
    candidates=pd.Index(lab).get_indexer(d.key)
    d['atlas']=candidates>=0
    cpm=cpm[candidates];mu=mu[candidates]
    for code,z in [('pseudobulk',cpm),('per_cell',mu)]:
        neuron=z[:,1]
        glia=z[:,2:6].mean(1)
        against=(np.log2(neuron+.5)-np.log2(glia+.5))
        d[code]=np.where(d.atlas,np.median(against,axis=1),np.nan)
        if code=='pseudobulk':
            d['neuron']=np.where(d.atlas,np.mean(neuron,axis=1),np.nan)
            d['glia']=np.where(d.atlas,np.mean(glia,axis=1),np.nan)
            d['oligo']=np.where(d.atlas,z[:,2].mean(1),np.nan)
            d['precursor']=np.where(d.atlas,z[:,4].mean(1),np.nan)
            d['atlas_reliable']=(d.atlas&((pos[candidates,1:6].sum((1,2)))>=35))
    k1=d.copy()
    k1.index.name='id'
    k1.to_csv(cache/'common_annot.tsv.gz',sep='\t')
    np.savez_compressed(cache/'common_expr.npz',x=x,y=y,idx=ii)
    keys=d.loc[d.key.isin(TARGETS)].reset_index()
    save(out,'joint_targets',keys)
    rows=[]
    for key,mask in [('shared',np.ones(len(d),bool)),('primary',d.main),('higher_coverage',d.strong),
          ('primary_atlas',d.main&d.atlas_reliable),('long',d.main&(d.gene>=500000)),
          ('primary_X',d.main&d.chrom_1.eq('X'))]:
        t=d[mask]
        rows.append(dict(group=key,n=len(t),first_median=t['first'].median(),second_median=t['second'].median(),
                median_span=t.gene.median(),long=(t.gene>=500000).sum(),atlas=t.atlas.sum(),spinal=t.atlas_reliable.sum(),
                targets=' '.join(sorted(set(TARGETS)&set(t.key)))))
    save(out,'joint_universe',rows)

def tables(cache):
    cache=Path(cache)
    d=pd.read_csv(cache/'common_annot.tsv.gz',sep='\t',dtype={'chrom_1':str,'chrom_2':str},keep_default_na=False,
                  na_values=[''],index_col='id')
    with np.load(cache/'common_expr.npz',allow_pickle=False) as z:
        x=z['x'];y=z['y'];ii=z['idx']
    return d,x,y,ii
if __name__=='__main__':
    assert __debug__ and len(sys.argv)==4
    build(*sys.argv[1:])
