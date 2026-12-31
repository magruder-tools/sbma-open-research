"""Additional aggregate covariates for investigating assay patterns.
The ST3 dictionary follows the 18 December crosswalk for unambiguous target labels.
"""
from core import clinical,experimental,davies,source
from openpyxl import load_workbook
import numpy as np
import pandas as pd
import itertools,re

SUN='41586_2023_6592_MOESM3_ESM.xlsx'

def dictionary(folder):
    wb=load_workbook(source(folder,SUN),read_only=True,data_only=True)
    def read(tab,skip):
        return (r for r in itertools.islice(wb[tab].values,skip,None) if r[0])
    assays=pd.DataFrame([dict(oid=r[1],Protein=r[2],panel=r[3],gene=r[4],accession=r[5],dilution=r[9],
            below=r[10],cv=r[11],qc=r[12]) for r in read('ST3',3)])
    assays=assays[(~assays.Protein.duplicated(keep=False))&(assays.Protein!='GLIPR1')]
    base=pd.DataFrame([dict(oid=r[0].split(':')[2],base=r[1],cells=r[3],season=r[5],bmi=r[7],fasting=r[9])
             for r in read('ST25',3)])
    assays=assays.merge(base,on='oid',how='left',validate='1:1')
    variants=pd.DataFrame([dict(oid=r[7].split(':')[2],rs=r[10]) for r in read('ST9',5)])
    assert len(variants)==14287
    for name,sentinel in [('arh','rs1354034'),('zfp','rs6993770')]:
        assays[name]=assays.oid.isin(variants.oid[variants.rs==sentinel])
    assays['platelet']=assays.arh|assays.zfp
    wb.close()
    return assays

def process(folder):
    # Exact protein names across the two studies, one row per protein after
    # averaging the two pilot-specific fitted coefficients when they differ.
    z=pd.read_excel(source(folder,'mmc3.xlsx'),header=1,sheet_name='Statistical Model Results')
    assert len(z)==7524
    z=z[['Protein','Olink ID','time point','log2 FC']].copy()
    unique=z.groupby('Protein')['Olink ID'].nunique()
    z=z.loc[z.Protein.isin(unique.index[unique==1])]
    times=z.pivot_table(index='Protein',columns='time point',values='log2 FC',aggfunc='mean')
    times.columns=['delay'+str(i) for i in times.columns]
    return times.reset_index()

def soma(folder):
    apt=pd.read_excel(source(folder,'pr5c00069_si_010.xlsx'),header=1)
    apt=apt[apt.UniProt.str.fullmatch(r'[A-Z0-9]{6}|[A-Z0-9]{10}',na=False)]
    s=apt.groupby('UniProt').agg(soma_H=('beta_H','median'),soma_FTC=('beta_FTC','median'),probes=('SeqId','size')).reset_index()
    tat=pd.read_excel(source(folder,'12014_2026_9604_MOESM20_ESM.xlsx'),header=None,skiprows=3)
    assert len(tat)==969
    fold=tat.groupby(3)[17].median()
    s['room24']=s.UniProt.map(fold)
    s['delayed_list']=s.UniProt.isin(fold.index)
    return s.rename(columns={'UniProt':'accession'})

def combined(folder):
    clin=clinical(folder)
    sun=dictionary(folder)
    a=clin.merge(sun,on='Protein',validate='1:1')
    assert len(a)==2914
    clean=a.accession.str.fullmatch(r'[A-Z0-9]{6}|[A-Z0-9]{10}',na=False)&~a.accession.duplicated(keep=False)
    assert clean.sum()==2897
    a['clean_id']=clean
    a['joint']=(a.NIH_q<.05)&(a.UCL_q<.05)&(a.min_lod>50)
    a['elig']=(a.min_lod>50)&(~a.seed)
    a['new']=a.panel.str.endswith('_II')
    a=a.merge(davies(folder),on='Protein',how='left',validate='1:1')
    expected=a.panel_D+np.where(a.extension.eq(True),'_II','')
    a['score_ok']=a.beta_D.notna()&(a.panel==expected)
    a=a.merge(experimental(folder),how='left',on='Protein',validate='1:1')
    a['exp_ok']=(a.oid==a.OlinkID)&(a.accession==a.UniProt)
    a=a.merge(process(folder),how='left',on='Protein',validate='1:1')
    a=a.merge(soma(folder),on='accession',how='left',validate='m:1')
    a['opp']=(a.NIH>0)&(a.UCL<0)
    return a
