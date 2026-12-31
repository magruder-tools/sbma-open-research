"""Which regions of annotated transcripts are measured by the existing array?
Use exact matches for mapping only. No nucleotide strings exported.
"""
from pathlib import Path
from collections import defaultdict
import sys,itertools,gzip
import pandas as pd
import numpy as np
from nuclei import save,checked
from chip_reader import read
from cord_array import status
from platform_check import REF,DATA,SIX

def positions(folder,cache,out):
    t,y,pre=status(cache)
    names=t.gene.isin(SIX)|t.platform.isin(SIX)
    active=t.detected|names
    by_gene=defaultdict(list)
    probes=read(checked(folder,DATA),set(t.probe[active]))
    use=np.load(Path(cache)/'chip_best.npy',allow_pickle=False)
    for k in t.index[active]:
        r=t.loc[k]
        left=r.start
        seq=[s for s,f in zip(probes[r.probe],use[left:left+r.oligos]) if f]
        assert len(seq)==r.unique_best
        by_gene[r.gene_id].append((k,seq))
    complement=bytes.maketrans(b'ACGT',b'TGCA')
    rows=[]
    with gzip.open(checked(folder,REF),'rb') as f:
        for head,lines in itertools.groupby(f,key=lambda x:x.startswith(b'>')):
            if head:
                h,=lines
                chunks=h.decode().split()
                tags=dict(v.split(':',1) for v in chunks[1:] if ':' in v)
                gene=tags['gene']
            elif gene in by_gene:
                fwd=b''.join(x.strip().upper() for x in lines)
                back=fwd.translate(complement)[::-1]
                for k,qs in by_gene[gene]:
                    hits=[];reverse=0;repeated=0
                    for piece in qs:
                        a,b=fwd.find(piece),back.find(piece)
                        if a>=0 or b>=0:
                            if a<0:reverse+=1
                            p=a if a>=0 else len(fwd)-b-len(piece)
                            hits.append(p+13)
                            if fwd.count(piece)+back.count(piece)>1:repeated+=1
                    if hits:
                        z=np.array(hits)
                        rows.append(dict(k=k,tx=chunks[0][1:],length=len(fwd),kind=tags['transcript_biotype'],
                            covered=len(hits),repeated=repeated,reverse=reverse,first=int(z.min()),
                            last=int(z.max()),center=float(np.median(z)),dist3=len(fwd)-np.median(z)))
    a=pd.DataFrame(rows).merge(t[['probe','gene','detected','unique_best','gene_id']],
                    left_on='k',right_index=True,validate='m:1')
    assert set(a.k)==set(t.index[active])
    a['full']=a.covered==a.unique_best
    a['coding']=a.kind.eq('protein_coding')
    a.to_csv(Path(cache)/'positions.tsv.gz',sep='\t',index=False)
    sub=a[a.gene.isin(SIX)].sort_values(['gene','tx','probe']).drop(columns=['k'])
    save(out,'chip_transcripts',sub)
    print('Probe-transcript pairs',len(a),'all exact-assigned components found together',a.full.sum(),
          'named targets',len(sub),flush=True)
    groups=[]
    for gene,d in a[a.detected&a.full&(a.repeated==0)&(a.reverse==0)&a.coding].groupby('gene'):
        # Consider each gene once. Prefer the most sets on a shared transcript, then the longest.
        cnt=d.groupby('tx',as_index=False).agg(n=('k','size'),length=('length','first'))
        row=cnt.sort_values(['n','length','tx'],ascending=[False,False,True]).iloc[0]
        subset=d[d.tx==row.tx].sort_values(['dist3','probe'])
        assert subset.dist3.is_monotonic_increasing
        if len(subset)<2:continue
        near,far=subset.iloc[0],subset.iloc[-1]
        groups.append(dict(gene=gene,tx=row.tx,length=row.length,n_shared=row.n,
                    near=near.probe,far=far.probe,k_near=near.k,k_far=far.k,
                    dist_near=near.dist3,dist_far=far.dist3,distance=far.dist3-near.dist3,
                    separated=near['first']>far['last'],coverage=(far.dist3-near.dist3)/row.length))
    g=pd.DataFrame(groups)
    g.to_csv(Path(cache)/'position_pairs.csv',index=False)
    print('Pairs',len(g),'over 1000 bases',sum(g.distance>=1000))
    save(out,'position_targets',g[g.gene.isin(SIX)].drop(columns=['k_near','k_far']))
    print(g[g.gene.isin(SIX)].to_string(index=False))

if __name__=='__main__':
    assert __debug__ and len(sys.argv)==4
    positions(*sys.argv[1:])
