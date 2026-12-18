"""Nearest fed binding peak to the annotated 5' end of a mouse gene (mm10)."""
import numpy as np,pandas as pd,gzip,re,sys
from pathlib import Path
def build(x,d):
    ids=[]
    with gzip.open(x/'Mus_musculus.GRCm38.102.gtf.gz','rt') as f:
        for line in f:
            if '\tgene\t' not in line:continue
            chrom,_,kind,l,r,_,strand,_,tags=line.rstrip().split('\t')
            if kind!='gene':continue
            gid=re.search(r'gene_id "([^"]+)"',tags)[1]
            ids.append((gid,'chr'+chrom,(int(l)-1 if strand=='+' else int(r)-1)))
    t=pd.DataFrame(ids,columns=['id','chrom','tss']).set_index('id')
    assert t.index.is_unique
    for fname,n,tag in [('GSM7226644_Lsd1.bed.gz',16616,'LSD1'),('GSM7226643_GR.bed.gz',14108,'GR')]:
        b=pd.read_csv(d/fname,header=None,sep='\t')
        assert len(b)==n and (b[2]>b[1]).all()
        t[tag]=10**9
        for c,h in b.groupby(0):
            sl=t.chrom==c
            if not sl.any():continue
            starts=np.r_[np.sort(h[1].values),10**10]
            ends=np.r_[-10**10,np.sort(h[2].values-1)]
            g=t.loc[sl,'tss'].values
            z=np.searchsorted(starts,g,side='right')
            dist=np.maximum(0,np.minimum(starts[z]-g,g-ends[z]))
            assert (dist>=0).all()
            for j in np.arange(0,len(g),max(1,len(g)//9)):
                brute=np.maximum(0,np.maximum(h[1]-g[j],g[j]-(h[2]-1))).min()
                assert dist[j]==brute
            t.loc[sl,tag]=dist
    return t
