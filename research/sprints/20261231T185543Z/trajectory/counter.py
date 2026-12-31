"""Map aggregate NCBI count data and write verified scratch inputs for the refit."""
from pathlib import Path
import sys,gzip,re
import numpy as np
import pandas as pd
from source import checked,save
from related import isogenic,metadata

def geneinfo(folder):
    fields=['GeneID','Symbol','chromosome','type_of_gene','dbXrefs']
    k=pd.read_table(checked(folder,'Homo_sapiens.gene_info.gz'),usecols=fields,keep_default_na=False)
    assert k.GeneID.is_unique
    k=k.set_index('GeneID').rename(columns={'Symbol':'symbol','type_of_gene':'kind','chromosome':'chrom'})
    k['stable']=k.dbXrefs.str.extract(r'Ensembl:(ENSG[0-9]{11})',expand=False)
    return k

def ncbi(folder,accession,metadata):
    k=geneinfo(folder)
    d=pd.read_table(checked(folder,accession+'_raw_counts_GRCh38.p13_NCBI.tsv.gz'),index_col='GeneID',keep_default_na=False)
    assert d.index.is_unique and d.columns.is_unique and set(d.columns)==set(metadata.gsm)
    d=d[metadata.gsm]
    assert np.issubdtype(d.to_numpy().dtype,np.integer) and d.min().min()>=0
    return d,k.reindex(d.index)

def prepare(folder,extra,local):
    a,s,e=isogenic(folder)
    n,k=ncbi(extra,'GSE248085',s)
    local=Path(local);local.mkdir(exist_ok=True,parents=True)
    assert (s.gsm==n.columns).all()
    a.astype(int).to_csv(local/'authors.tsv',sep='\t')
    n.to_csv(local/'ncbi.tsv',sep='\t')

if __name__=='__main__':
    prepare(*sys.argv[1:])
