"""Independent lab signatures against the published NIH and UCL contrasts.
No sample-level assay data are used. Source hashes are checked before reading.
"""
import csv,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
import pymupdf
from scipy.stats import spearmanr

ROOT=Path(__file__).resolve().parent
START={'CA1','CA2','SLC4A1','PF4','PPBP','GP1BA'}
LABS=set('ALT AST CK Cholesterol Creatinine FFA Free_Testosterone GGT GH Glucose IGF1 Insulin Testosterone Triglycerides'.split())
JCI='jci.insight.176383.sdval.xlsx'
OL='pr5c00069_si_011.xlsx'
SOMA='pr5c00069_si_010.xlsx'

def source(folder,name):
    with (ROOT/'sources.tsv').open() as f:
        row,=[x for x in csv.DictReader(f,delimiter='\t') if x['file']==name]
    p=Path(folder)/name
    assert hashlib.sha256(p.read_bytes()).hexdigest()==row['sha256'],name
    return p

def save(out,name,rows):
    p=Path(out)
    p.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(rows).to_csv(p/(name+'.csv'),index=False,float_format='%.8g',lineterminator='\n')

def clinical(folder):
    df=pd.read_excel(source(folder,JCI),sheet_name='Fig2 B.D+Fig3',header=1)
    labs=df.Protein.isin(LABS)
    assert labs.sum()==14
    df=df[~labs]
    assert np.allclose(df.Log2FoldChange/df.se,df.t)
    assert not df.duplicated(['Study','Protein']).any()
    frames=[]
    for site in ['NIH','UCL']:
        x=df.loc[df.Study==site].set_index('Protein')
        frames.append(x[['Log2FoldChange','se','P','padj','AboveLOD']].rename(
            columns={'Log2FoldChange':site,'se':site+'_se','P':site+'_p','padj':site+'_q','AboveLOD':site+'_lod'}))
    x=frames[0].join(frames[1],how='inner').reset_index()
    assert len(x)==2923
    x['min_lod']=x[['NIH_lod','UCL_lod']].min(axis=1)
    x['diff']=x.NIH-x.UCL
    x['se_diff']=np.hypot(x.NIH_se,x.UCL_se)
    x['z_diff']=x['diff']/x.se_diff
    x['seed']=x.Protein.isin(START)
    # Original forty from a previous release, also independently derivable below.
    x['previous']=(x.NIH_q<.05)&(x.UCL_q<.05)&(x.NIH*x.UCL>0)&(x.min_lod>50)
    assert x.previous.sum()==40
    return x

def experimental(folder):
    df=pd.read_excel(source(folder,OL),header=1)
    assert len(df)==1472 and df.OlinkID.nunique()==1472
    assert df['p-value_H'].lt(.05).sum()==718
    x=df.loc[~df.Assay.duplicated(keep=False)&~df.UniProt.str.contains('_')].copy()
    assert x.Assay.is_unique and x.UniProt.is_unique
    x['rbc']=x.RBC.eq('Y')
    return x.rename(columns={'Assay':'Protein','p-value_H':'p_H','p-value_FTC':'p_FTC'})

def davies(folder):
    rows=[]
    with pymupdf.open(source(folder,'mmc1.pdf')) as doc:
        for i in range(7,22):
            bits=[x.strip() for x in doc[i].get_text().splitlines() if x.strip()]
            cells=bits[bits.index('FDR')+1:]
            assert len(cells)%4==0
            for label,e,p,q in np.array(cells).reshape(-1,4):
                if label=="Biomarker":
                    assert (e,p,q)==("Estimate","P value","FDR")
                    continue
                panel,protein=label.split('_',1)
                ext=protein.startswith('II_')
                if ext:protein=protein[3:]
                assert float(q)<=.01
                rows.append(dict(Protein=protein,beta_D=float(e),panel_D=panel,extension=ext))
    d=pd.DataFrame(rows)
    assert len(d)==1112
    return d[~d.Protein.duplicated(keep=False)].copy()

def summary(x,v,name):
    t=x.dropna(subset=[v])
    assert not t.Protein.duplicated().any()
    out=dict(comparison=name,external=v,proteins=len(t))
    for label in ['diff','z_diff','NIH','UCL','se_diff']:
        out['rho_'+label]=spearmanr(t[v],t[label]).statistic if len(t)>=3 else np.nan
    out['same_sign_as_gap']=np.mean(t[v]*t['diff']>0)
    return out
