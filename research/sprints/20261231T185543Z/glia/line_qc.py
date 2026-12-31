"""GSE247374. Check the deposited eight-library design and identify transformed columns.
No fresh differential-expression test is made. No pairing or independent passage is assumed.
"""
from pathlib import Path
from nuclei import checked,BULK,metadata,save
import pandas as pd
import numpy as np
import openpyxl,sys

TITLES=[f'AR{r}Q-{i}' for r in [19,97] for i in range(1,5)]
READS=[k+'_Read_Count' for k in TITLES]
TPM=[k+'_TPM' for k in TITLES]
NORMS=['N_'+k for k in TITLES]
def load_cell(folder):
    q=metadata(folder,'GSE247374')
    names=q['!Sample_title']
    assert names==[s.replace('AR19Q','AR17Q') for s in TITLES]
    assert q['!Sample_geo_accession']==['GSM'+str(7888018+i) for i in range(8)]
    w=openpyxl.load_workbook(checked(folder,BULK),read_only=True,data_only=True)
    tab=w['data2']
    values=tab.values
    cols=next(values)
    assert list(cols[40:48])==READS and list(cols[16:24])==TPM and list(cols[32:40])==NORMS
    h=['Gene_ID','Gene_Symbol','gene_biotype']+list(cols[16:48])
    idx=[cols.index(n) for n in h]
    r=pd.DataFrame(([v[j] for j in idx] for v in values),columns=h)
    w.close()
    assert len(r)==16798
    assert r.Gene_ID.is_unique
    assert r[READS].notna().all().all()
    y=r[READS].to_numpy(dtype=float)
    assert (y>=0).all() and np.equal(y,np.floor(y)).all()
    return r

def qc(folder,cache,out):
    m=metadata(folder,'GSE247374')
    r=load_cell(folder)
    counts=r[READS].to_numpy(float)
    tpm=r[TPM].to_numpy(float)
    assert np.isfinite(tpm).all() and (tpm>=0).all()
    # The deposited table is already filtered. Scale only the supplied features.
    cpm=counts/counts.sum(axis=0)*1e6
    a=np.log2(1+cpm[counts.sum(axis=1)>=10])
    centered=a-a.mean(axis=1,keepdims=True)
    _,s,v=np.linalg.svd(centered,full_matrices=False)
    for i in range(len(s)):
        if v[i,np.argmax(abs(v[i]))]<0:v[i]*=-1
    distance=np.sqrt(((a.T[:,None,:]-a.T[None,:,:])**2).sum(axis=2))
    corr=np.corrcoef(a.T)
    labels=['short'+str(i) for i in range(1,5)]+['long'+str(i) for i in range(1,5)]
    rows=[];pairs=[]
    for i,k in enumerate(labels):
        same=[j for j in range(8) if i!=j and i//4==j//4]
        other=[j for j in range(8) if i//4!=j//4]
        rows.append(dict(label=k,GSM=m['!Sample_geo_accession'][i],geo_title=m['!Sample_title'][i],
            file_title=TITLES[i],gene_count=int((counts[:,i]>0).sum()),supplied_reads=int(counts[:,i].sum()),
            sum_TPM=tpm[:,i].sum(),PC1=s[0]*v[0,i],PC2=s[1]*v[1,i],PC1_fraction=s[0]**2/(s@s),
            PC2_fraction=s[1]**2/(s@s),within_distance=distance[i,same].mean(),between_distance=distance[i,other].mean(),
            within_r=corr[i,same].mean(),between_r=corr[i,other].mean(),nearest=labels[np.argsort(distance[i])[1]]))
        for j in range(i):
            pairs.append(dict(left=k,right=labels[j],distance=distance[i,j],pearson=corr[i,j]))
    save(out,'cell_libraries',rows)
    save(out,'cell_pairs',pairs)
    r.to_csv(Path(cache)/'cell_table.tsv.gz',index=False,sep='\t')
    print('Samples',len(rows),'genes',len(r),'included for PCA',len(a),'unique names',r.Gene_Symbol.nunique())
    print('Normalized columns',r[NORMS].min().min(),r[NORMS].max().max())
    print('Empty or NA in numeric columns',(r.iloc[:,3:].eq('NA') | r.iloc[:,3:].isna()).sum().sum())

if __name__=='__main__':
    assert __debug__ and len(sys.argv)==4
    qc(*sys.argv[1:])
