"""Quantify the GSE217297 motor-region contrasts and measure portability of list membership."""
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd
import tarfile,itertools,sys
from docx import Document
from scipy.stats import spearmanr
from source import checked,save
from related import PR,CONTEXT,metadata
from estimates import orthologs
from contrasts import contrast,program

STUDY='GSE217297'
REGIONS=['Brachial','Lumbar']
EXTRA='PRPH CHODL LIX1 HRK PVALB HOXC11 SEMA3E C1QL3 ISL1 ISL2 BCOR FOXC1 DCX TBX1 PAX3 PAX7'.split()
INDIV=list(dict.fromkeys(PR+sum(CONTEXT.values(),[])+EXTRA))
DROP=set(PR+CONTEXT['motor']+CONTEXT['neuronal']+['BCOR','PRPH'])
def lists(source):
    d=Document(checked(source,'elife-84596-supp3.docx'))
    assert len(d.tables)==3
    sets={}
    for region,t,n in zip(REGIONS,d.tables[:2],[53,96]):
        rows=[[v.text.strip() for v in r.cells] for r in t.rows]
        assert rows[0]==['Gene symbol','Gene ID','log2.fc','log2.baseMean','raw.pval']
        z=pd.DataFrame(rows[1:],columns=['mouse','mouse_id','beta','base','p']).set_index('mouse_id')
        assert len(z)==n and z.index.is_unique and z.mouse.is_unique
        assert z.index.str.fullmatch('[0-9]+').all()
        for key in ['beta','base','p']:z[key]=z[key].astype(float)
        assert (z.beta<-.5).all() and (z.p<.05).all()
        sets[region]=z
    both=sets['Brachial'].index.intersection(sets['Lumbar'].index)
    assert len(both)==9
    assert sets['Brachial'].loc[both,'mouse'].equals(sets['Lumbar'].loc[both,'mouse'])
    sets['Shared']=sets['Lumbar'].loc[both]
    sets['Lumbar_only']=sets['Lumbar'].drop(both)
    sets['Brachial_only']=sets['Brachial'].drop(both)
    return sets

def human_lists(source):
    ref=orthologs(source).set_index('entrez_m')
    assert ref.symbol_h.is_unique
    d=lists(source)
    return {key:v.join(ref[['symbol_m','symbol_h','entrez_h']]) for key,v in d.items()}

def by_name(source):
    # Keep FAM155A as the historical label used for the human targets in this study.
    x=orthologs(source)
    x['label']=x.symbol_h.replace({'NALF1':'FAM155A'})
    x=x[x.label.isin(INDIV)].set_index('label')
    assert x.index.is_unique
    return x

def read(folder):
    meta=metadata(folder,STUDY)
    assert len(meta)==12
    cols=[]
    qc=[];bad=set()
    with tarfile.open(checked(folder,STUDY+'_RAW.tar')) as arch:
        assert set(arch.getnames())==set(meta.file)
        for i,r in enumerate(meta.itertuples()):
            region=REGIONS[i//6]
            group=['cnt','mut'][(i//3)%2]
            rep=i%3+1
            assert r.title==f'{region}, {group}, E12.5, rep{rep}'
            assert r.file==f'{r.gsm}_{region}_{group}_rep{rep}.tab.gz'
            assert r.genotype==('Isl2 +/-' if group=='cnt' else 'Isl2 -/-')
            t=pd.read_table(arch.extractfile(r.file),compression='gzip',index_col='Gene ID',dtype={'Gene ID':str},
                      keep_default_na=False)
            assert np.isfinite(t[['FPKM','TPM']].values).all() and t[['FPKM','TPM']].min().min()>=0
            assert abs(t.TPM.sum()-1.e6)<.1 and t.index.str.fullmatch('[0-9]+').all()
            dup=t.index[t.index.duplicated(keep=False)]
            bad.update(dup.tolist())
            cols.append(t[['FPKM','TPM']].groupby(level=0).sum())
            qc.append(dict(region=region,genotype=group,rep=rep,rows=len(t),ids=t.index.nunique(),
                        duplicate_rows=len(dup),duplicate_ids=dup.nunique(),positive=(t.TPM>0).sum(),total_tpm=t.TPM.sum()))
    assert all(k.index.equals(cols[0].index) for k in cols)
    ids=cols[0].index.difference(pd.Index(list(bad)))
    mats={k:pd.concat([x[k].loc[ids] for x in cols],axis=1) for k in ['TPM','FPKM']}
    for row in qc:row.update(excluded_ids_any_file=len(bad),retained=len(ids))
    return mats,qc

def run(folder,source,out):
    data,qc=read(folder)
    save(out,'pool_inputs',qc)
    panels=human_lists(source)
    selected=by_name(source)
    result=defaultdict(list)
    for region,labels in panels.items():
        for key,row in labels.iterrows():
            result['pool_orthologs'].append(dict(panel=region,entrez_mouse=key,reported_symbol=row.mouse,
                     mgi_symbol=row.symbol_m,human=row.symbol_h,entrez_human=row.entrez_h,
                     unique_in_all=key in data['TPM'].index))
    for metric,a in data.items():
        for offset in ([.1,.5,1] if metric=='TPM' else [.5]):
            z=np.log2(a+offset)
            for j,region in enumerate(REGIONS):
                meta=dict(region=region,scale=metric,offset=offset)
                u=z.iloc[:,6*j+3:6*j+6];v=z.iloc[:,6*j:6*j+3]
                for name in INDIV:
                    r=dict(**meta,human=name)
                    if name in selected.index:
                        lab=selected.loc[name]
                        key=lab.entrez_m
                        r.update(mouse=lab.symbol_m,id=key,measured=key in a.index)
                        if key in a.index:
                            ctrl=a.loc[key].to_numpy()[6*j:6*j+3];case=a.loc[key].to_numpy()[6*j+3:6*j+6]
                            r.update(heterozygote=ctrl.mean(),mutant=case.mean(),lowest=min(ctrl.min(),case.min()),
                                   highest=max(ctrl.max(),case.max()),ratio_means=case.mean()/ctrl.mean() if ctrl.mean() else np.nan,
                                   **contrast(u.loc[key],v.loc[key]))
                            if key in panels[region].index:
                                r.update(published_lfc=panels[region].loc[key,'beta'],published_raw_p=panels[region].loc[key,'p'])
                    result['pool_targets'].append(r)
                for name,panel in panels.items():
                    ids=panel.index.intersection(a.index)
                    ef=(u.loc[ids].mean(1)-v.loc[ids].mean(1))
                    prior=panel.loc[ids,'beta']
                    result['pool_agreement'].append(dict(**meta,reference=name,total=len(panel),available=len(ids),
                         matched_segment=(name==region),num_higher=(ef>0).sum(),num_lower=(ef<0).sum(),all_lower=(u.loc[ids].max(1)<v.loc[ids].min(1)).sum(),
                         overlap_one_to_one=panel.symbol_h.notna().sum(),
                         rho=spearmanr(ef,prior).statistic if name==region else None,mean_stated=prior.mean() if name==region else None,
                         median_absolute_difference=(ef-prior).abs().median() if name==region else None,
                         **program(u.loc[ids].to_numpy(),v.loc[ids].to_numpy())))
                for key,genes in CONTEXT.items():
                    ids=pd.Index(selected.reindex(genes).entrez_m.dropna()).intersection(a.index)
                    if len(ids)>0:
                        result['pool_context'].append(dict(**meta,panel=key,total=len(genes),**program(u.loc[ids].to_numpy(),v.loc[ids].to_numpy())))
    for name,r in result.items():save(out,name,r)
if __name__=='__main__':
    run(*sys.argv[1:])
