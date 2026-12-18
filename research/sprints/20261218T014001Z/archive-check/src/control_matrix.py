"""Independent bookkeeping check of the technical reference GSE221480; no clinical comparison."""
from replication import design
from archive import *
import tarfile
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
def main(a):
    files={'GSE221480_RAW.tar':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE221nnn/GSE221480/suppl/GSE221480_RAW.tar',
           '36185_S1.xlsx':'https://pmc-oa-opendata.s3.amazonaws.com/PMC9902403.1/41467_2023_36185_MOESM4_ESM.xlsx'}
    docs=[fetch(url,a.inputs/k) for k,url in files.items()]
    write(a.out/'control_matrix_inputs.tsv',docs)
    labels=design(a)
    x={}
    with gzip.open(a.inputs/'gencode.vM25.transcripts.fa.gz','rt') as stream:
        for line in stream:
            if not line.startswith('>'):continue
            first,second=line[1:].split('|')[:2];x[first.split('.')[0]]=second.split('.')[0]
    data={};mappings=[]
    with tarfile.open(a.inputs/'GSE221480_RAW.tar') as top:
        for name in top.getnames():
            gsm=name.split('_')[0];group=labels[gsm][1]
            with tarfile.open(mode='r:gz',fileobj=top.extractfile(name)) as sample:
                f=next(z for z in sample.getnames() if z.endswith('/quant.sf'))
                q=pd.read_csv(sample.extractfile(f),sep='\t')
                genes=q.Name.map(x)
                mappings.append(dict(GSM=gsm,arm=group,filename=name,transcripts=len(q),
                         mapped_transcripts=genes.notna().sum(),retained_TPM_fraction=q.TPM[genes.notna()].sum()/q.TPM.sum()))
                data[gsm]=q.groupby(genes)[['TPM','NumReads']].sum()
    write(a.out/'control_mapping.tsv',mappings)
    lists=pd.read_excel(a.inputs/'36185_S1.xlsx',sheet_name=['DEGs 1M','DEGs 2M'])
    checks=[]
    for age in [1,2]:
        ref=lists[f'DEGs {age}M'].set_index('ensembl').log2FoldChange
        for scale in ['TPM','NumReads']:
            y=pd.DataFrame({k:v[scale] for k,v in data.items()}).fillna(0)
            m=[k for k in y if labels[k][1]==f'{age}mo_AR100Q'];w=[k for k in y if labels[k][1]==f'{age}mo_WT']
            y=1.e6*y/y.sum()
            z=np.log2((y[m].mean(axis=1)+.01)/(y[w].mean(axis=1)+.01))
            common=ref.index.intersection(z.index)
            u=ref.loc[common];v=z.loc[common]
            checks.append(dict(age_months=age,metric=scale,mutant_n=len(m),WT_n=len(w),
                        source_genes=len(ref),mapped=len(common),direction_agreement=int((u*v>0).sum()),
                        agreement_fraction=float((u*v>0).mean()),spearman=spearmanr(u,v).statistic))
    write(a.out/'control_contrasts.tsv',checks)
if __name__=='__main__':main(arguments())
