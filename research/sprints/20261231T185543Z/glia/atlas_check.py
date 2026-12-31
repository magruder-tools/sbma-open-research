"""Pressure-test interpretation of the human lumbar atlas labels and measurement depth."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from spinal_reference import M,reference,TYPES,QUERY,checked,save

def run(folder,cache,out):
    m=pd.read_csv(checked(folder,M),index_col=0)
    counts=m.nCount_RNA.to_numpy()
    age=m['sample'].to_numpy()
    motor=m.subtype_annotation.eq("Motoneurons").to_numpy()
    other=m.top_level_annotation.eq("Neurons").to_numpy()&~motor
    ol=m.top_level_annotation.eq("Oligodendrocytes").to_numpy()
    prec=m.top_level_annotation.eq("OPC").to_numpy()
    astro=m.top_level_annotation.eq("Astrcytes").to_numpy()
    mic=m.top_level_annotation.eq("Microglia").to_numpy()
    with np.load(Path(cache)/'cord_audit.npz',allow_pickle=False) as f:
        a={k:f[k].astype(float) for k in f.files}
    with np.load(Path(cache)/'cord_atlas.npz',allow_pickle=False) as f:
        names=f['labels'];t=f['total']
    rows=[];effect=[];support=[]
    for tag,cells in [('motoneurons',motor),('other neurons',other),('oligo',ol),('precursor',prec),
                      ('astrocyte',astro),('microglia',mic)]:
        for threshold in [0,3000,5000]:
            mask=cells & (counts>=threshold)
            units=np.bincount(age[mask],minlength=8)[1:]
            present=units>0
            totals=np.bincount(age[mask],weights=counts[mask],minlength=8)[1:]
            rows.append(dict(group=tag,min_counts=threshold,nuclei=mask.sum(),samples=present.sum(),
              smallest=units[present].min(),largest=units.max(),largest_share=units.max()/units.sum(),
              median_genes=np.median(m.nFeature_RNA.to_numpy()[mask]),
              median_counts=np.median(counts[mask])))
            for gene,v in a.items():
                y=np.bincount(age[mask],weights=v[mask],minlength=8)[1:]
                counts1=np.bincount(age[mask],weights=(v[mask]>0),minlength=8)[1:]
                cpm=1.e6*y[present]/totals[present]
                pct=counts1[present]/units[present]
                effect.append(dict(group=tag,min_counts=threshold,gene=gene,n=mask.sum(),n_donors=present.sum(),
                     expressed_donors=(y>0).sum(),detected=counts1.sum(),mean_detection=pct.mean(),
                     any_cpm=1.e6*y.sum()/totals.sum(),mean_cpm=cpm.mean(),median_cpm=np.median(cpm)))
    save(out,'cord_atlas_depth',rows)
    save(out,'cord_atlas_depth_genes',effect)
    # Concordance across samples for atlas-defined neuron and precursor enrichment.
    label,cpm,mu,pos,sizes=reference(cache)
    for key in a:
        i=pd.Index(label).get_loc(key)
        for method,arr in [('sum',cpm),('per_nucleus',mu)]:
            for r,s in [(1,2),(1,3),(1,4),(1,5),(2,5),(4,2),(0,1)]:
                y=arr[i,r];z=arr[i,s]
                ratio=(y+.5)/(z+.5)
                support.append(dict(gene=key,method=method,numerator=TYPES[r],denominator=TYPES[s],
                    higher=(y>z).sum(),median_ratio=np.median(ratio),mean_log2=np.log2(ratio).mean(),
                    lowest=ratio.min(),highest=ratio.max()))
    save(out,'cord_atlas_enrichment',support)
if __name__=='__main__':
    assert __debug__ and len(sys.argv)==4
    run(*sys.argv[1:])
