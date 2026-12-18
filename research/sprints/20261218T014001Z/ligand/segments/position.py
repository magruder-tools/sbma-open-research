"""P63p. Position-matched controls for exon 1 undercoverage in two mouse muscle series."""
from segments import prior,sources,SEP
from molecules import cached,REF,REFSITE,REFSHA
from pathlib import Path
from collections import Counter,defaultdict
import re,sys,gzip
import pandas as pd
import numpy as np
U='ENSMUSG00000029223'


def codes(d,fetch):
    p=cached(d/REF,REFSITE+REF,REFSHA,fetch)
    seq={}
    with gzip.open(p,'rt') as f:
        key=None
        for row in f:
            if row.startswith('>'):
                key=row.split()[0][1:] if ' transcript_biotype:protein_coding ' in row else None
                if key:seq[key]=''
            elif key:seq[key]+=row.strip().upper()
    return seq


def codingmodels(d,fetch):
    seq=codes(d,fetch)
    exons=defaultdict(dict)
    name={};types=defaultdict(set)
    with gzip.open(d/'mouse.exon_sums.M023.gtf.gz','rt') as f:
        for s in f:
            if 'transcript_type "protein_coding";' not in s:continue
            g=re.search(r'gene_id "([^".]+)',s)[1]
            t=re.search(r'transcript_id "([^"]+)',s)[1]
            types[g].add(t)
            if t not in seq:continue
            key=re.search(r'recount_exon_id "([^"]+)',s)[1]
            j=int(re.search(r'exon_number (\d+);',s)[1])
            name[t]=g
            assert j not in exons[t]
            exons[t][j]=key
    def length(k):
        a,b=k.split('|')[1:3]
        return int(b)-int(a)+1
    best={}
    for t,v in exons.items():
        g=name[t]
        if len(v)<4 or sum(map(length,v.values()))!=len(seq[t]):continue
        if not re.fullmatch(r'chr(?:1?\d|X|Y)',v[1].split('|')[0]):continue
        rank=(-len(seq[t]),t)
        if g not in best or rank<best[g]:best[g]=rank
    meta={};take={}
    for g,(_,t) in sorted(best.items()):
        v=exons[t]
        first=seq[t][:length(v[1])]
        assert len(first)>0 and set(v)==set(range(1,len(v)+1))
        if set(first)-set('ACGT'):continue
        take[g]=[v[i] for i in range(1,len(v)+1)]
        ln=list(map(length,take[g]))
        gc=(first.count('G')+first.count('C'))/len(first)
        meta[g]=[len(seq[t]),len(first),gc,sum(ln[1:-1]),sum(ln[2:-1]),ln[-1],len(types[g]),len(v)]
    assert best[U][1]=='ENSMUST00000031131.10'
    return pd.DataFrame.from_dict(meta,orient='index',columns='length width gc inner inner3 last copies exons'.split()),take


def study(d,c,s,meta,take):
    md,gs=prior(c,s)
    want=set(k for v in take.values() for k in v)
    y={}
    with gzip.open(d/f'sra.exon_sums.{s}.M023.gz','rt') as f:
        for line in f:
            if line.startswith('chromosome|'):order=line.strip().split('\t')[1:]
            k,a=line.split('\t',1) if '\t' in line else ('','')
            if k not in want:continue
            v=np.fromstring(a,dtype=np.int64,sep='\t')
            assert len(v)==len(md)
            if k in y:assert np.array_equal(y[k],v)
            y[k]=v
    assert set(y)==want and list(md.index)==order
    v=np.array([[y[a[0]],sum(y[w] for w in a[1:-1]),sum(y[w] for w in a[2:-1]),y[a[-1]]]
                for g,a in take.items()])
    assert list(take)==list(meta.index)
    v=v/meta[['width','inner','inner3','last']].values[:,:,None]/gs.values[None,None,:]*1e9
    out=[]
    arm='DN_14' if s==SEP[0] else 'WT_VEH_DEN'
    for anchor,col in [('inner',1),('inner3',2),('last',3)]:
        val=v[:,:,md.arm.eq(arm).values].mean(2)
        tab=meta.copy()
        tab['abundance']=val[:,col]
        tab['first']=val[:,0]
        tab=tab[tab.abundance>=1].copy()
        tab['ratio']=tab['first']/tab.abundance
        target=tab.loc[U]
        tab=tab.drop(U)
        for sample,w in [('all',tab),('one',tab.loc[tab.copies==1])]:
            terms={k:(np.log2(w[k]/target[k]) if k!='gc' else (w.gc-target.gc)/.1)**2
                   for k in ['length','width','abundance','gc']}
            for t,names in [('none',[]),('length+width',['length','width']),
                            ('+abundance',['length','width','abundance']),('+GC',list(terms))]:
                dist=sum((terms[k] for k in names),start=pd.Series(0,index=w.index))
                ix=dist.sort_values(kind='stable').index
                for n in ([50,200,500] if names else [len(w)]):
                    z=w.loc[ix[:n]]
                    q=z.ratio
                    out.append([s,arm,anchor,sample,t,len(z),target.ratio,(q<=target.ratio).mean(),
                        *q.quantile([.1,.5,.9]),*target[['length','width','gc','abundance']],
                        *z[['length','width','gc','abundance']].median(),np.sqrt(dist.loc[z.index].max())])
    return out


if __name__=='__main__':
    d,c,out=map(Path,sys.argv[1:4])
    sources(d,False)
    m,g=codingmodels(d,'--fetch' in sys.argv)
    print('eligible models',len(m),'target',m.loc[U].to_dict(),flush=True)
    r=[]
    for s in SEP:
        r+=study(d,c,s,m,g)
        print(s,len(r),flush=True)
    df=pd.DataFrame(r,columns=('study arm denom controls match n target lower q10 q50 q90 nt start GC signal '
                               'controlLength controlFirst controlGC controlSignal maxDist').split())
    df.to_csv(out/'position.csv',index=False,float_format='%.10g')
