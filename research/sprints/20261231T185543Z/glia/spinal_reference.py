"""Build a donor-balanced adult lumbar reference from GSE190442.
Do not pool people, infer disease effects here, or equate an atlas tag with lineage.
"""
from pathlib import Path
import sys,gzip,csv,re
import numpy as np
import pandas as pd
from nuclei import checked,save

M='GSE190442_aggregated_metadata_postqc.csv.gz'
C='GSE190442_aggregated_counts_postqc.csv.gz'
TYPES=['Motoneurons','Other neurons','Oligodendrocytes','Astrcytes','OPC','Microglia','Other']
QUERY='MID1 AR CHAT SLC5A7 MNX1 ISL1 ISL2 SLC18A3 NEFL NEFH PRPH STMN2 SYP SNAP25 TUBB3 MAP2 ELAVL3 RBFOX3 SOX2 NES PAX6 MBP PLP1 CNP AIF1 SLC1A2 GFAP PDGFRA ASIC2 FAM155A NALF1 CNTNAP2 KCNIP4 GRIP1 NRXN3 UTS2 CALCA CALCB VIP'.split()

def inputs(folder,cache,out):
    m=pd.read_csv(checked(folder,M),index_col=0)
    assert len(m)==55289 and m.index.is_unique and set(m['sample'])==set(range(1,8))
    groups=m.top_level_annotation.copy()
    assert m.loc[m.subtype_annotation.eq('Motoneurons'),'top_level_annotation'].eq('Neurons').all()
    groups[m.top_level_annotation.eq('Neurons')]='Other neurons'
    groups[m.subtype_annotation.eq('Motoneurons')]='Motoneurons'
    groups=groups.where(groups.isin(TYPES),'Other')
    k=pd.Index(TYPES).get_indexer(groups)*7+m['sample'].to_numpy()-1
    n=len(TYPES)*7
    sizes=np.bincount(k,minlength=n)
    assert (sizes>0).all()
    counts=m.nCount_RNA.to_numpy(dtype=np.int64);features=m.nFeature_RNA.to_numpy(dtype=np.int64)
    labels=[];mats=[];pos=[];means=[];audit={}
    depth=np.zeros(len(m),np.int64);nfeat=depth.copy()
    with gzip.open(checked(folder,C),'rb') as f:
        header=next(csv.reader([f.readline().decode()]))
        identity=m.index.str.replace('-','.',regex=False)
        assert identity.is_unique and len(header)==len(m)+1 and not header[0]
        assert list(identity)==header[1:]
        for j,line in enumerate(f):
            tag,rest=line.split(b',',1)
            label=tag.strip(b'"').decode()
            labels.append(label)
            val=np.fromstring(rest,dtype=np.int32,sep=',')
            assert val.size==len(m) and val.min()>=0
            depth+=val
            h,=np.nonzero(val)
            nfeat[h]+=1
            ix=k[h]
            mats.append(np.bincount(ix,weights=val[h],minlength=n).astype(np.int64))
            pos.append(np.bincount(ix,minlength=n))
            means.append(np.bincount(ix,weights=val[h]/counts[h],minlength=n)*1e6/sizes)
            if label in QUERY:audit[label]=val
            if j%10000==0:print(j,flush=True)
    print(len(labels),len(set(labels)),np.count_nonzero(depth-counts),np.count_nonzero(nfeat-features),flush=True)
    assert np.array_equal(counts,depth) and np.array_equal(features,nfeat)
    assert len(set(labels))==len(labels)
    toarray=lambda a:np.stack(a).reshape(len(labels),len(TYPES),7)
    cache=Path(cache);cache.mkdir(exist_ok=True,parents=True)
    np.savez_compressed(cache/'cord_atlas.npz',labels=np.asarray(labels,dtype=str),total=toarray(mats),
                 positive=toarray(pos),mean=toarray(means),size=sizes.reshape(len(TYPES),7))
    np.savez_compressed(cache/'cord_audit.npz',**audit)
    groups0=[]
    for i,label in enumerate(TYPES):
        use=(groups==label).to_numpy()
        here=sizes[7*i:7*i+7]
        groups0.append(dict(archive_group=label,total_nuclei=use.sum(),smallest=here.min(),largest=here.max(),
            total_counts=counts[use].sum(),nonzero_counts=features[use].sum(),median_counts=np.median(counts[use]),
            median_genes=np.median(features[use])))
    save(out,'cord_atlas_groups',groups0)

def reference(cache):
    with np.load(Path(cache)/'cord_atlas.npz',allow_pickle=False) as z:
        lab=z['labels'];tot=z['total'];pos=z['positive'];mu=z['mean'];nc=z['size']
    cpm=tot/tot.sum(0)*1e6
    assert np.isclose(cpm.sum(0),1e6).all() and np.isclose(mu.sum(0),1e6).all()
    return lab,cpm,mu,pos,nc

def summaries(cache,out):
    lab,cpm,mu,pos,nc=reference(cache)
    rows=[]
    for name in QUERY:
        if name not in lab:continue
        i,=np.flatnonzero(lab==name)
        for j,label in enumerate(TYPES):
            a=cpm[i,j];b=mu[i,j];p=pos[i,j]/nc[j]
            rows.append(dict(gene=name,archive_group=label,positive=pos[i,j].sum(),any=(pos[i,j]>0).sum(),
             mean_fraction=p.mean(),median_fraction=np.median(p),mean_cpm=a.mean(),median_cpm=np.median(a),
             mean_cell_cpm=b.mean(),median_cell_cpm=np.median(b)))
    save(out,'cord_atlas_markers',rows)
if __name__=='__main__':
    assert __debug__ and len(sys.argv)==4
    inputs(*sys.argv[1:])
    summaries(*sys.argv[2:])
