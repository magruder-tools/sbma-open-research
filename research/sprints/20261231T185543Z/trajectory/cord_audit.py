"""Independence, library information, sex-linked transcripts and composition of deposited TPMs."""
from collections import defaultdict
import numpy as np
import pandas as pd
import sys,re
from source import checked,save
from cord import bulk,SERIES,prior_checked,QUESTIONS
import csv,gzip

LINKS={'GSE261519':'PRJNA1087370','GSE286003':'PRJNA1207460'}
MARKERS='Xist Ddx3y Eif2s3y Uty Kdm5d Zfy1 Erdr1 Mid1 Ddx3x Eif2s3x Kdm5c Kdm6a Ar Rest'.split()
def links(folder,other,key,qc):
    acc=LINKS[key]
    t=pd.read_table(checked(other,acc+'_links.tsv'),keep_default_na=False)
    assert len(t)==len(qc) and t.study_accession.eq(acc).all()
    assert t.library_strategy.eq('RNA-Seq').all() and t.library_layout.eq('PAIRED').all()
    assert t.library_selection.eq('cDNA').all()
    assert t.run_alias.eq(t.experiment_alias).all() and t.run_alias.str.endswith('_r1').all()
    t.index=t.run_alias.str.removesuffix('_r1')
    assert set(t.index)==set(q['gsm'] for q in qc)
    with gzip.open(prior_checked(folder,key+'_series_matrix.txt.gz'),'rt') as f:
        rows=[r for r in csv.reader(f,delimiter='\t') if r and r[0].startswith('!Sample_')]
    order,=[r[1:] for r in rows if r[0]=='!Sample_geo_accession']
    title,=[r[1:] for r in rows if r[0]=='!Sample_title']
    assert order==[q['gsm'] for q in qc]
    t=t.loc[order]
    for k,v in [('BioSample','sample_accession'),('SRA','experiment_accession')]:
        x,=[[u.split('/')[-1].split('=')[-1] for u in r[1:]] for r in rows if r[0]=='!Sample_relation' and r[1].startswith(k+':')]
        assert t[v].tolist()==x
    assert all(a in ('',b) for a,b in zip(t.sample_title,title))
    assert all(a in ('',b) for a,b in zip(t.sample_alias,t.index))
    return t

def allsamples(folder,other):
    rows=[];parts=[];runs=[]
    for s in SERIES:
        inp,qc,_=bulk(folder,s)
        ann=links(folder,other,s,qc)
        z=pd.concat([a for a,dt,key in inp.values()],axis=1,join='inner')
        assert z.columns.tolist()==[r['label'] for r in qc]
        z.columns=[r['gsm'] for r in qc]
        rows+=qc;parts.append(z);runs.append(ann)
    meta=pd.DataFrame(rows).set_index('gsm')
    ann=pd.concat(runs);data=pd.concat(parts,axis=1,join='inner')
    assert meta.index.is_unique and meta.index.equals(data.columns) and meta.index.equals(ann.index)
    assert len(meta)==42 and data.index.is_unique
    for key in ['experiment_accession','sample_accession','run_accession','secondary_sample_accession']:
        assert ann[key].is_unique
    md5=[v for l in ann.fastq_md5 for v in l.split(';')]
    assert len(md5)==len(set(md5))==84
    return meta,ann,data

def compare(meta,data):
    arr=data.to_numpy()
    use=np.median(arr,axis=1)>=1
    log=np.log2(arr[use]+.5)
    centered=log-log.mean(1,keepdims=True)
    un=np.corrcoef(log.T)
    cc=np.corrcoef(centered.T)
    star=np.corrcoef(((np.maximum(-2,np.minimum(2,centered)))/(log.std(1,keepdims=True)+.05)).T)
    m=meta.reset_index()
    pairs=[]
    for i in range(len(m)):
        for j in range(i):
            a,b=arr[:,i],arr[:,j]
            common=(a>0)&(b>0)
            pairs.append(dict(gsm_a=m.gsm[i],gsm_b=m.gsm[j],same_series=m.series[i]==m.series[j],
               same_age=m.age[i]==m.age[j],same_label=m.group[i]==m.group[j],same_file=m.file[i]==m.file[j],
               both_positive=common.sum(),positive_equal=((a==b)&common).sum(),positive_different=((a!=b)&common).sum(),
               typical_abs_log_change=np.median(abs(log[:,i]-log[:,j])),raw_corr=un[i,j],centered_corr=cc[i,j],scaled_corr=star[i,j]))
    assert len(pairs)==861
    return pairs

def named(d):
    names=d.index.to_series()
    mask={k:names.str.match(pat,case=False) for k,pat in {
        'hemoglobin':r'^(?:Hba|Hbb|Hbq|Hbe|Hbg|Hbz)(?:\d|[-]|$)',
        'mitochondrial':r'^(?:mt-.+|ND[1-6]L?|CYTB|ATP[68]|COX[123])$','immunoglobulin':r'^Ig[hkl](?:[vdj][0-9][0-9a-z-]*|c[0-9]?|[madge]|g[1-3][bc]?)$',
        'ribosomal':r'^Rp[ls](?:[0-9]|p[0-9])'}.items()}
    return {k:d.index[v] for k,v in mask.items()}

def occupancies(d):
    # The same ten or hundred rows for each sample, plus separately selected top rows.
    rows=named(d)
    for n in (1,10,100):
        rows['global_top'+str(n)]=d.mean(1).nlargest(n).index
    return rows

def run(folder,other,out):
    meta,ena,d=allsamples(folder,other)
    result=defaultdict(list)
    result['cord_pairs']=compare(meta,d)
    kinds=occupancies(d)
    for k,ids in kinds.items():
        rank=d.loc[ids].mean(1).sort_values(ascending=False)
        result['cord_abundance'].append(dict(group=k,genes=len(ids),top5=' '.join(rank.index[:5]),
          mean_share_percent=100*(d.loc[ids].sum()/d.sum()).mean()))
    for i,v in meta.iterrows():
        a=ena.loc[i];base=dict(gsm=i,series=v.series,age=v.age,group=v.group)
        result['cord_runs'].append(dict(**base,srx=a.experiment_accession,biosample=a.sample_accession,run=a.run_accession,
            alias_present=bool(a.sample_alias),title_present=bool(a.sample_title),model=a.instrument_model,
            paired_fragments=a.read_count,bases_per_pair=a.base_count/a.read_count,submitted=v.submitted,public=a.first_public))
        result['cord_linked'].append(dict(**base,**{k:d.loc[k,i] if k in d.index else None for k in MARKERS}))
        z=d[i];u=z.nlargest(10)
        result['cord_major'].append(dict(**base,shared_id_total=z.sum(),largest=u.index[0],largest_percent=100*u.iloc[0]/z.sum(),
          ten_percent=100*u.sum()/z.sum(),positive=(z>0).sum(),**{k:100*z[ids].sum()/z.sum() for k,ids in kinds.items()}))
    for s,subs in QUESTIONS.items():
        for age,p,q in subs:
            block=meta.series.eq(s)&meta.age.eq(age)
            ii=block&meta.group.eq(p);jj=block&meta.group.eq(q)
            assert ii.sum()==jj.sum()==3
            z=d.loc[:,ii|jj]
            ok=z.median(1)>=1
            log=np.log2(z[ok]+.5)
            dist=log.loc[:,ii].mean(1)-log.loc[:,jj].mean(1)
            for k,ids in kinds.items():
                total=z.sum()
                share=z.loc[ids].sum()/total
                u=share[ii].mean();v=share[jj].mean()
                adj=-np.log2(1-share)
                r=dist.loc[~dist.index.isin(ids)]
                result['cord_composition'].append(dict(series=s,age=age,numerator=p,denominator=q,panel=k,
                   top_in_pair=' '.join(z.loc[ids].mean(1).nlargest(3).index),
                   numerator_pct=100*u,denominator_pct=100*v,raw_median=2**dist.median(),others_median=2**r.median(),
                   others_adjusted_median=2**(r.median()+adj[ii].mean()-adj[jj].mean())))
            for k in [1,5,10,25,100,500]:
                # Rank genes by average TPM across both arms without using the direction.
                y=z.mean(1).nlargest(k).index
                share=z.loc[y].sum()/z.sum()
                adj=-np.log2(1-share)
                r=dist.loc[~dist.index.isin(y)]
                result['cord_dominants'].append(dict(series=s,age=age,numerator=p,denominator=q,n_genes=k,
                   top=' '.join(y[:5]),numerator_pct=100*share[ii].mean(),denominator_pct=100*share[jj].mean(),
                   raw_median=2**dist.median(),others_median=2**r.median(),
                   others_adjusted_median=2**(r.median()+adj[ii].mean()-adj[jj].mean())))
    for n,v in result.items():save(out,n,v)
if __name__=='__main__':
    run(*sys.argv[1:])
