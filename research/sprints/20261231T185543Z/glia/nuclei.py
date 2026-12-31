"""GSE248684. Check raw deposited 10x matrices and report alternative QC flows.
The library is one unit. No rows representing individual nuclei are published.
"""
from pathlib import Path
from functools import lru_cache
from scipy.io import mmread
from scipy.sparse import csr_matrix
import numpy as np
import pandas as pd
import sys, hashlib, gzip, re, csv, openpyxl, gc

D=Path(__file__).resolve().parent
WEEKS=[3,6,9,13]
LIBS=[c+str(w) for c in 'AW' for w in WEEKS]
SUP='jciinsight-10-182123-s032.xlsx'
BULK='GSE247374_Oli-neu_RNA-seq_data2.xlsx'
REF='mouse.gene_sums.M023.gtf.gz'
CAND=['Asic2','Fam155a','Cntnap2','Grip1','Nrxn3']

@lru_cache(None)
def checked(folder,name):
    row,=[r for r in csv.DictReader((D/'sources.tsv').open(),delimiter='\t') if r['file']==name]
    path=Path(folder)/name
    with path.open('rb') as f:
        assert hashlib.file_digest(f,'sha256').hexdigest()==row['sha256'],name
    return path

def save(dest,label,rows):
    Path(dest).mkdir(exist_ok=True,parents=True)
    table=pd.DataFrame(rows)
    table.to_csv(Path(dest)/(label+'.csv'),index=False,float_format='%.9g',lineterminator='\n')

def metadata(folder,gse):
    with gzip.open(checked(folder,gse+'_series_matrix.txt.gz'),'rt') as f:
        return {r[0]:r[1:] for r in csv.reader(f,delimiter='\t') if r and r[0].startswith('!Sample_')}

def features(folder):
    path=checked(folder,'GSM7918776_A3_features.tsv.gz')
    x=pd.read_csv(path,sep='\t',header=None,names=['id','gene','assay'])
    assert x.id.is_unique and len(x)==32285 and x.assay.eq('Gene Expression').all()
    x['unique']=~x.gene.duplicated(keep=False)
    x['key']=x.gene.where(x['unique'],x.id)
    assert x.key.is_unique
    return x

def annotation(folder):
    f=features(folder)
    rows=[]
    for r in gzip.open(checked(folder,REF),'rt'):
        chrom,origin,feat,start,end,exon,strand,phase,a=r.rstrip().split('\t')
        assert feat=='gene'
        kv=dict(re.findall(r'(\w+) "([^"]+)"',a))
        rows.append(dict(id=kv['gene_id'].split('.')[0],symbol=kv['gene_name'],biotype=kv['gene_type'],
            span=int(end)-int(start)+1,exon=int(exon),chrom=chrom))
    z=pd.DataFrame(rows)
    z=z[~z.id.duplicated(keep=False)]
    return f.merge(z,how='left',on='id',validate='1:1')

def cutoffs(x,names):
    mt=np.array([('mt-' in n) for n in names])
    n=np.diff(x.indptr)
    total=np.asarray(x.sum(axis=1)).ravel()
    mit=np.asarray(x[:,mt].sum(axis=1)).ravel()
    return n,total,mit

def select(x,names,minimum=3,inclusive=False,top=3000,mtlimit=1):
    keep=np.bincount(x.indices,minlength=x.shape[1])>=minimum
    y=x[:,keep]
    n,total,mit=cutoffs(y,names[keep])
    if inclusive:sel=(n>=200)&(n<=top)&(100*mit<=mtlimit*total)
    else:sel=(n>200)&(n<top)&(100*mit<mtlimit*total)
    return sel,keep,n,total,mit

@lru_cache(None)
def design(folder):
    x=metadata(folder,'GSE248684')
    assert x['!Sample_title']==[('AR97Q_' if k[0]=='A' else 'Wild type_')+k[1:]+'w' for k in LIBS]
    assert x['!Sample_geo_accession']==['GSM'+str(7918776+i) for i in range(8)]
    return {k:[s[i].split('/')[-1] for s in [x['!Sample_supplementary_file_'+str(j)] for j in range(1,4)]] for i,k in enumerate(LIBS)}

def original(folder,lib,names):
    bc,feat,mtx=design(folder)[lib]
    bars=[s.strip() for s in gzip.open(checked(folder,bc),'rt')]
    assert len(set(bars))==len(bars)
    rows=gzip.open(checked(folder,feat),'rt').read()
    assert rows==gzip.open(checked(folder,design(folder)['A3'][1]),'rt').read()
    with gzip.open(checked(folder,mtx),'rb') as f:
        x=mmread(f).T
    assert x.shape==(len(bars),len(names))
    assert x.dtype.kind in 'iu' and x.data.min()>0 and x.data.max()<65536
    y=x.astype(np.uint16).tocsr()
    assert x.nnz==y.nnz and y.has_canonical_format
    return y

def store(cachedir,x,lib):
    # Compact, lossless representation of all features for fast repeated local checks.
    d=Path(cachedir)
    d.mkdir(exist_ok=True,parents=True)
    delta=np.diff(x.indices,prepend=0).astype(np.int16)
    np.savez_compressed(d/(lib+'.npz'),v=x.data,d=delta,p=x.indptr)
    y=restore(cachedir,lib)
    assert np.array_equal(x.indptr,y.indptr) and np.array_equal(x.indices,y.indices) and np.array_equal(x.data,y.data)

def restore(cachedir,lib):
    with np.load(Path(cachedir)/(lib+'.npz'),allow_pickle=False) as z:
        p=z['p']
        return csr_matrix((z['v'],np.cumsum(z['d'],dtype=np.int32),p),shape=(len(p)-1,32285))

def source_sheets(folder):
    return openpyxl.load_workbook(checked(folder,SUP),read_only=True,data_only=True)

def reference_counts(folder):
    z=source_sheets(folder)
    r=list(z['Fig.1C'].values)
    z.close()
    return {k.replace('_',''):(int(t),int(o)) for k,t,o in zip(r[1][1:],r[12][1:],r[2][1:])}

def inspect(folder,cachedir,out):
    names=features(folder).gene.to_numpy()
    fig=reference_counts(folder)
    rows=[]
    for lib in LIBS:
        x=original(folder,lib,names)
        store(cachedir,x,lib)
        sel,keep,n,total,mit=select(x,names)
        print(lib,len(n),sum(sel),fig[lib],flush=True)
        alt=select(x,names,minimum=1,inclusive=True)[0]
        strict=select(x,names,minimum=1)[0]
        # mt- can also appear inside a gene name. Verify the relevant set.
        assert all(g.startswith('mt-') for g in names if 'mt-' in g)
        rows.append(dict(lib=lib,cells=len(n),features_kept=keep.sum(),umis=int(x.sum()),
            median_umi_raw=np.median(total),median_features_raw=np.median(n),
            fail_low=(n<=200).sum(),fail_high=(n>=3000).sum(),
            fail_mt_only=((n>200)&(n<3000)&(100*mit>=total)).sum(),strict_QC=sel.sum(),
            strict_all_genes=strict.sum(),inclusive_all_genes=alt.sum(),
            median_umi_QC=np.median(total[sel]),median_features_QC=np.median(n[sel]),
            median_mt_pct_QC=np.median(100*mit[sel]/total[sel]),paper_Fig1C=fig[lib][0],paper_OL=fig[lib][1]))
        del x
        gc.collect()
    assert sum(r['cells'] for r in rows)==70046
    save(out,'quality',rows)
    print(pd.DataFrame(rows).sum(numeric_only=True)[['cells','strict_QC','strict_all_genes','inclusive_all_genes','paper_Fig1C','paper_OL']])

if __name__=='__main__':
    assert __debug__ and len(sys.argv)==4, 'python nuclei.py INPUT PRIVATE_CACHE OUT'
    inspect(*sys.argv[1:])
