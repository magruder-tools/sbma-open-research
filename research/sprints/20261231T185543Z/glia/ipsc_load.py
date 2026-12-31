"""Check donor/condition labels and read existing RNA summaries from GSE138053.
Every source is checksum-verified. Cache expression tables locally, report only aggregates.
"""
from pathlib import Path
import csv,gzip,itertools,sys,io,zipfile,re
import xml.etree.ElementTree as et
from collections import Counter
import numpy as np
import pandas as pd
from PIL import Image
from nuclei import checked,save

MID='ENSG00000101871'
AR='ENSG00000169083'
SERIES='GSE138053_series_matrix.txt.gz'
ANNOT='Homo_sapiens.GRCh38.82.chr.gtf.gz'
DOC='41419_2022_5001_MOESM3_ESM.docx'
FIELDS={'TPM':'tpm','Unique gene reads':'ug','Total gene reads':'tg','Unique exon reads':'ue',
 'Total exon reads':'te','Unique exon-exon reads':'uj','Total exon-exon reads':'tj',
 'Unique intron reads':'ui','Total intron reads':'ti'}
COLS=['Name','Chromosome','Gene ID','Gene length','Exon length','Exons']

def labels(folder,out):
    with gzip.open(checked(folder,SERIES),'rt') as f:
        items=[r for r in csv.reader(f,delimiter='\t') if r and r[0].startswith('!Sample_')]
    def record(key):
        ans,=[r[1:] for r in items if r[0]=='!Sample_'+key]
        assert len(ans)==26
        return ans
    details={}
    for row in items:
        if row[0]=='!Sample_characteristics_ch1':
            col=row[1].split(': ',1)[0]
            assert col not in details and all(el.startswith(col+': ') for el in row[1:])
            details[col]=[el.split(': ',1)[1].strip() for el in row[1:]]
    meta=pd.DataFrame(details)
    meta['gsm']=record('geo_accession')
    meta['title']=record('title')
    meta=meta[meta.tissue.eq('iPSC')].copy()
    cols=['sample group','culture condition','biological replicate','donor','author reference id','author sample id']
    assert meta.gsm.tolist()==['GSM'+str(n) for n in range(4097476,4097488)]
    assert meta['sample group'].tolist()==['SBMA']*6+['Control']*6
    assert meta['culture condition'].tolist()==['DHT','EtOH']*6
    assert meta['biological replicate'].tolist()==list('112233')*2
    for k in ('donor','author reference id'):
        assert pd.factorize(meta[k])[0].tolist()==[0,0,1,1,2,2,3,3,4,4,4,4]
    assert meta['author sample id'].is_unique
    assert meta.gender.eq('Male').all()
    for label,r in meta.iterrows():
        assert r.title==r['sample group']+'_iPSC_'+r['culture condition']+'_Bioreplicate_'+r['biological replicate']
    # Resolve archive links using both alias and BioSample. Runs do not add donors.
    for tag in ('BioSample','SRA'):
        v,=[r[1:] for r in items if r[0]=='!Sample_relation' and r[1].startswith(tag+':')]
        meta[tag]=[v[i].split('/')[-1].split('=')[-1] for i in meta.index]
    ena=pd.read_csv(checked(folder,'PRJNA574351.tsv'),sep='\t')
    ena=ena[ena.sample_accession.isin(meta.BioSample)].copy()
    assert ena.run_accession.is_unique and len(ena.sample_accession.unique())==12
    assert (ena.base_count==152*ena.read_count).all()
    for i,row in meta.iterrows():
        rec=ena[ena.sample_accession==row.BioSample]
        assert rec.experiment_accession.eq(row.SRA).all() and rec.run_alias.str.startswith(row.gsm+'_').all()
        if row['sample group']=='Control':
            xml=et.parse(checked(folder,row.BioSample+'.xml')).getroot().find('SAMPLE')
            assert xml.attrib['alias']==row.gsm and xml.attrib['accession']==row.BioSample
            data={z.findtext('TAG'):z.findtext('VALUE') for z in xml.findall('.//SAMPLE_ATTRIBUTE')}
            assert all(row[k]==data[k].strip() for k in cols)
    for i,tag in enumerate(('GeneLevel','TranscriptLevel'),1):
        files=record('supplementary_file_'+str(i))
        meta[tag]=[files[i].split('/')[-1] for i in meta.index]
        assert all(fn.startswith(gsm+'_') and tag in fn for fn,gsm in zip(meta[tag],meta.gsm))
    outrows=[]
    for (group,con),z in meta.groupby(['sample group','culture condition'],sort=True):
        runs=ena[ena.sample_accession.isin(z.BioSample)]
        outrows.append(dict(group=group,condition=con,geo=len(z),samples=z['author sample id'].nunique(),
                     biosamples=z.BioSample.nunique(),experiments=z.SRA.nunique(),runs=len(runs),
                     donor_labels=z.donor.nunique(),line_labels=z['author reference id'].nunique(),
                     min_pairs=runs.groupby('sample_accession').read_count.sum().min(),
                     max_pairs=runs.groupby('sample_accession').read_count.sum().max()))
    save(out,'ipsc_units',outrows)
    return meta

def genes(folder,meta,cache,out):
    x={v:[] for v in FIELDS.values()}
    for i,file in enumerate(meta.GeneLevel):
        f=pd.read_csv(checked(folder,file),sep='\t',usecols=COLS+list(FIELDS),dtype={'Chromosome':str},keep_default_na=False)
        assert len(f)==60448 and f['Gene ID'].is_unique
        assert abs(f.TPM.sum()-1e6)<.01
        if not i:labels=f[COLS].copy().set_index('Gene ID')
        f=f.set_index('Gene ID').loc[labels.index]
        assert f[labels.columns].equals(labels)
        for k,tag in FIELDS.items():
            vals=f[k].to_numpy(dtype=float)
            assert np.isfinite(vals).all() and (vals>=0).all()
            if tag!='tpm':assert (vals==np.floor(vals)).all()
            x[tag].append(vals)
    x={k:np.stack(v,axis=1) for k,v in x.items()}
    labels.to_csv(Path(cache)/'ip_labels.tsv.gz',sep='\t')
    np.savez_compressed(Path(cache)/'ip_counts.npz',**x)
    audit(labels,x,out)
    return labels,x

def audit(labels,x,out):
    mid=labels.index.get_loc(MID)
    assert labels.Name.iloc[mid]=='MID1'
    rows=[]
    for k in ['ug','tg','ue','te','ui','ti','uj','tj']:
        for length in ('Gene length','Exon length'):
            bp=labels[length].to_numpy()[:,None]
            assert np.all(bp>0)
            z=x[k]/bp
            tpm=z*1e6/z.sum(axis=0)
            d=np.abs(tpm-x['tpm'])
            r=np.maximum(1.e-5,x['tpm'])
            ratio=tpm/r
            # Would a constant library rescaling align nonzero rows?
            central=np.nanmedian(np.where((tpm>0)&(x['tpm']>0),ratio,np.nan),axis=0)
            rows.append(dict(class_of_reads=k,length=length,median_abs=np.median(d),
                    max_abs=d.max(),fraction_within_1e_5=(d<1e-5).mean(),sum_abs_per_million=d.sum(0).mean(),
                    mid_max_abs=d[mid].max(),mid_median_abs=np.median(d[mid]),
                    max_rescaled_abs=np.max(np.abs(tpm/central-x['tpm']))))
    save(out,'ipsc_tpm_check',rows)
    rows=[]
    for desc,v in [('unique_g_e_i',x['ug']-x['ue']-x['ui']),('total_g_e_i',x['tg']-x['te']-x['ti']),
                   ('unique_g_e_i_j',x['ug']-x['ue']-x['ui']-x['uj']),
                   ('total_g_e_i_j',x['tg']-x['te']-x['ti']-x['tj'])]:
        rows.append(dict(residual=desc,n=v.size,all_zero=(v==0).mean(),
                  mid_zero=(v[mid]==0).mean(),mid_abs_max=np.abs(v[mid]).max(),max_abs=np.abs(v).max(),
                  min_aggregate_fraction=(v.sum(0)/x['tg'].sum(0)).min(),
                  max_aggregate_fraction=(v.sum(0)/x['tg'].sum(0)).max()))
    save(out,'ipsc_read_identities',rows)

def transcripts(folder,meta,cache,out):
    symbols=['MID1','AR']
    sums=[];rows=[];totals=[]
    for i,file in enumerate(meta.TranscriptLevel):
        use=['Gene ID','Gene name','Transcript ID','TPM','Transcript length','Unique transcript reads','Total transcript reads']
        f=pd.read_csv(checked(folder,file),sep='\t',usecols=use,keep_default_na=False)
        assert len(f)==173113 and f['Transcript ID'].is_unique and abs(f.TPM.sum()-1e6)<.01
        f=f.rename(columns={'Unique transcript reads':'unique','Total transcript reads':'total'})
        sums.append(f.groupby('Gene ID',sort=True).TPM.sum())
        g=f[f['Gene ID'].isin([MID,AR])].copy()
        assert set(g['Gene name'])==set(symbols)
        g['col']=i
        rows.append(g)
        totals.append([f['unique'].sum(),f.total.sum()])
    z=pd.concat(rows)
    z.to_csv(Path(cache)/'ip_tx.tsv.gz',sep='\t',index=False)
    s=pd.concat(sums,axis=1)
    assert np.isfinite(s.to_numpy()).all()
    s.to_csv(Path(cache)/'ip_txsum.tsv.gz',sep='\t')
    np.save(Path(cache)/'ip_txtotal.npy',np.asarray(totals))
    return z,s

def load(cache):
    d=Path(cache)
    labels=pd.read_csv(d/'ip_labels.tsv.gz',index_col=0,sep='\t',dtype={'Chromosome':str},keep_default_na=False)
    with np.load(d/'ip_counts.npz',allow_pickle=False) as z:x={k:z[k] for k in z.files}
    s=pd.read_csv(d/'ip_txsum.tsv.gz',sep='\t',index_col=0,keep_default_na=False)
    tx=pd.read_csv(d/'ip_tx.tsv.gz',sep='\t',keep_default_na=False)
    return labels,x,s,tx

def run(folder,cache,out):
    Path(cache).mkdir(exist_ok=True,parents=True)
    meta=labels(folder,out)
    print('metadata linked',flush=True)
    genes(folder,meta,cache,out)
    print('counts verified',flush=True)
    transcripts(folder,meta,cache,out)
    print('transcripts verified',flush=True)
if __name__=='__main__':
    assert __debug__ and len(sys.argv)==4
    run(*sys.argv[1:])
