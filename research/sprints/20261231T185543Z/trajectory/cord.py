"""Animal-level projections in two public SBMA mouse RNA series, accession by accession."""
from pathlib import Path
import gzip,csv,itertools,sys
from collections import defaultdict
import numpy as np
import pandas as pd
from source import save
from related import prior_checked,CONTEXT
from contrasts import program,contrast
from pool import by_name,lists,DROP

SERIES={'GSE261519':[
  ('WT_vs_AR97Q_vs_ARASO_P7','P7','P7',['WT','AR97Q','ARASO'],8146063,'Mar 13 2024'),
  ('WT_vs_AR97Q_13week','W13','',['WT','AR97Q'],8146072,'Mar 13 2024'),
  ('ScrambleASO_vs_Rest4ASO_P7','P7','',['ScrambleASO','Rest4ASO'],8146078,'Mar 13 2024'),
  ('ARASO_13week','W13','',['ARASO'],8703872,'Dec 30 2024')],
 'GSE286003':[
  ('WT_vs_AR97Q_vs_testosterone','P7','',['WT','AR97Q','T'],8714717,'Jan 07 2025'),
  ('AR-24Q','P7','',['AR24Q'],9197417,'Aug 25 2025'),
  ('Scramble_vs_Rest_ASO3','P7','',['Scramble','RestASO3'],9197420,'Aug 25 2025')]}
TRANS={'ARASO':'AR-ASO','T':'Testosterone','Scramble':'Scramble-ASO','ScrambleASO':'Scramble-ASO',
       'RestASO3':'Rest-ASO3','Rest4ASO':'Rest4-ASO'}
QUESTIONS={'GSE261519':[
  ('P7','ARASO','AR97Q'),('P7','AR97Q','WT'),('P7','ARASO','WT'),('W13','AR97Q','WT'),('W13','ARASO','AR97Q'),
  ('W13','ARASO','WT'),('P7','Rest4ASO','ScrambleASO')],
 'GSE286003':[('P7','AR97Q','WT'),('P7','T','AR97Q'),('P7','T','WT'),('P7','AR24Q','WT'),
              ('P7','AR97Q','AR24Q'),('P7','RestASO3','Scramble')]}
def bulk(folder,series):
    with gzip.open(prior_checked(folder,series+'_series_matrix.txt.gz'),'rt') as f:
        rows=[r for r in csv.reader(f,delimiter='\t') if r and r[0].startswith('!Sample_')]
    def get(key):
        a,=[r[1:] for r in rows if r[0]=='!Sample_'+key]
        return a
    gsm=get('geo_accession');date=get('submission_date');titles=get('title')
    assert len(gsm)==len(set(gsm))
    proc=[r[1:] for r in rows if r[0]=='!Sample_data_processing']
    assert all(any('mm10' in s for s in j) and any('TPM' in s for s in j) for j in zip(*proc))
    fields=[r[1:] for r in rows if r[0]=='!Sample_characteristics_ch1']
    result={};qc=[];ids=set();bad=set()
    for label,age,prefix,groups,first,dt in SERIES[series]:
        name=series+'_'+label+'.txt.gz'
        f=prior_checked(folder,name)
        with gzip.open(f,'rb') as fh:encoding='utf-16' if fh.read(2)==b'\xff\xfe' else 'utf-8'
        raw=pd.read_table(f,index_col=0,keep_default_na=False,encoding=encoding)
        assert len(raw)==45777 and np.isfinite(raw).all().all() and raw.min().min()>=0
        assert list(raw.columns)==[prefix+k+'_0'+str(i) for k in groups for i in [1,2,3]]
        dup=raw.index.duplicated(keep=False)
        assert dup.sum()==(4 if 'Rest_ASO3' in name else 0)
        bad.update(raw.index[dup])
        for j,group in enumerate(groups):
            y=raw.iloc[:,3*j:3*j+3]
            for i,(k,v) in enumerate(y.items()):
                key='GSM'+str(first+j*3+i)
                a=gsm.index(key)
                specs=dict(r[a].split(': ',1) for r in fields if r[a])
                assert titles[a].replace(' ','').endswith('rep'+str(i+1))
                assert titles[a].startswith({'P7':'P7','W13':'13 week'}[age]) and date[a]==dt
                assert specs['tissue']=='Spinal cord'
                assert specs.get('age',age)==age
                assert specs['genotype']=={'WT':'WT','AR24Q':'AR-24Q'}.get(group,'AR-97Q')
                assert specs['treatment']==TRANS.get(group,'N/A' if series=='GSE261519' else 'NT')
                assert key not in ids
                ids.add(key)
                qc.append(dict(series=series,gsm=key,age=age,group=group,rep=i+1,label=k,file=name,
                   submitted=dt,encoding=encoding,rows=len(v),duplicated_rows=int(dup.sum()),
                   positive=(v>0).sum(),total=v.sum(),top10_percent=100*v.nlargest(10).sum()/v.sum(),**specs_for_table(specs)))
            result[age,group]=(y.loc[~dup],dt,name)
    assert set(gsm)==ids
    return result,qc,bad
def specs_for_table(specs):
    return {k:specs[k] for k in ['genotype','treatment']}

def definitions(source):
    pan=lists(source)
    glia=Path(__file__).resolve().parents[1]/'glia'/'results'/'cord_reference_genes.csv'
    p=pd.read_csv(glia,keep_default_na=False)
    assert not p.duplicated().any()
    reg={name:d.mouse.tolist() for name,d in pan.items()}
    sm={k:v.gene.tolist() for k,v in p.groupby('panel',sort=False)}
    bm=by_name(source).symbol_m.replace({'Nalf1':'Fam155a'}).to_dict()
    bm.update(RPLP0='Rplp0',REST='Rest',SYP='Syp',MB='Mb',P2RY12='P2ry12')
    panel={**reg,**sm}
    for name,genes in CONTEXT.items():
        m=[bm[x] for x in genes]
        if name=='six':assert m==panel[name]
        else:panel['context_'+name]=m
    for name,genes in reg.items():
        use=[g for g in genes if g not in ['Uts2b','Uts2','Isl2']]
        panel[name+'_core']=use
        panel[name+'_clean']=[g for g in use if g not in {bm[x] for x in DROP}]
    assert len(panel['Shared_core'])==7
    assert all(len(i)==len(set(i)) and len(i)>0 for i in panel.values())
    targets=sorted(set(bm.values()).union(*reg.values()))
    return panel,targets,reg

def between(a,b,set1,set2):
    # Remove overlaps from the reference only, keeping each target intact.
    ref=[g for g in set2 if g not in set1]
    assert ref
    x=a.loc[set1].mean(0)-a.loc[ref].mean(0)
    y=b.loc[set1].mean(0)-b.loc[ref].mean(0)
    return dict(reference_n=len(ref),**contrast(x,y))

def run(folder,source,out):
    results=defaultdict(list)
    panel,targets,reg=definitions(source)
    for series in SERIES:
        data,qc,bad=bulk(folder,series)
        results['cord_ledger'].extend(qc)
        for age,case,ctrl in QUESTIONS[series]:
            x,dt1,f1=data[age,case]
            y,dt2,f2=data[age,ctrl]
            keep=x.index.intersection(y.index)
            x=x.loc[keep];y=y.loc[keep]
            assert keep.is_unique and len(keep)>45000
            base=dict(series=series,age=age,numerator=case,denominator=ctrl)
            good={k:[g for g in v if g in keep] for k,v in panel.items()}
            missing=set(targets)-set(keep)
            results['cord_coverage'].append(dict(**base,common=len(keep),cross_file=f1!=f2,cross_date=dt1!=dt2,
                   targets=len(targets),unavailable=len(missing),absent=' '.join(sorted(missing))))
            for k,v in panel.items():
                if len(v)!=len(good[k]):
                    results['cord_exclusions'].append(dict(**base,panel=k,original=len(v),retained=len(good[k]),
                     omitted=' '.join(sorted(set(v)-set(good[k])))))
            abund=np.median(np.c_[x,y],axis=1)
            for floor in [.5,.1,1]:
                meta=dict(**base,offset=floor)
                a,b=np.log2(x+floor),np.log2(y+floor)
                shift=a.mean(1)-b.mean(1)
                for cut in [.1,1,5,25]:
                    valid=abund>=cut
                    d=shift[valid]
                    results['cord_background'].append(dict(**meta,median_tpm_min=cut,genes=len(d),higher=(d>1.e-10).sum(),
                       median_fold=2**d.median(),lower_quartile=2**d.quantile(.25),upper_quartile=2**d.quantile(.75),
                       overall_fold=2**d.mean(),**{k:v for k,v in contrast(a[valid].mean(0),b[valid].mean(0)).items() if k in ['omit_each_min','omit_each_max']}))
                for g in targets:
                    if g not in keep:continue
                    u,v=x.loc[g],y.loc[g]
                    change=contrast(a.loc[g],b.loc[g])
                    if floor==.5:
                        results['cord_genes_'+series[3:]].append(dict(**meta,gene=g,
                          numerator_tpm=u.mean(),denominator_tpm=v.mean(),ratio_of_means=u.mean()/v.mean() if v.mean()>0 else np.nan,
                          min_tpm=min(u.min(),v.min()),max_tpm=max(u.max(),v.max()),**change))
                    if g in ['Uts2b','Uts2','Prkg1','Ar','Mid1','Arhgef4','Fam135b','Isl2','Bcor','Rest']+panel['six']+panel['context_motor']:
                        results['cord_key'].append(dict(**meta,gene=g,**change))
                for k,genes in good.items():
                    if not genes:continue
                    r=program(a.loc[genes].to_numpy(),b.loc[genes].to_numpy())
                    u,v=x.loc[genes].sum(0).mean(),y.loc[genes].sum(0).mean()
                    i=shift.loc[genes].abs().idxmax()
                    q=dict(**meta,panel=k,panel_size=len(panel[k]),above_one=(abund[keep.get_indexer(genes)]>=1).sum(),
                         sum_ratio=u/v if v>0 else np.nan,extreme=i,**r)
                    name='cord_panels' if floor==.5 else 'cord_sensitivity'
                    results[name].append(q)
                if floor!=.5:continue
                for k in ['six','ion','synaptic','top20','other_top','Shared_core','Brachial_core','Lumbar_core',
                         'Lumbar_only_core','Shared_clean','Lumbar_clean','context_motor','context_cholinergic','context_identity',
                         'Uts2b','Uts2','Fam135b','Ar','Prkg1','Mid1','Arhgef4','Isl2']:
                    genes=good[k] if k in good else [k]
                    for ref in ['neuron_control','longer','myelin_control','context_motor','marker_neuron']:
                        g=good[ref]
                        if not set(g)-set(genes):continue
                        results['cord_denominator_'+series[3:]].append(dict(**meta,query=k,reference=ref,
                          **between(a,b,genes,g)))
    for name,rs in results.items():save(out,name,rs)

if __name__=='__main__':
    run(*sys.argv[1:])
