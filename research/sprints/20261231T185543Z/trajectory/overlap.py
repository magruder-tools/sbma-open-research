"""GSE140015 and GSE138053. Distinguish repeated deposited measurements from donor overlap."""
from pathlib import Path
import sys,tarfile,hashlib,re
import numpy as np
import pandas as pd
from source import checked,save
from related import metadata,ena,load,COLS,FIELDS,common,PR,CONTEXT,prior_checked
from joint import center

def read(folder,prior,cache):
    d=metadata(folder,'GSE140015')
    old=metadata(prior,'GSE138053',prior_checked)
    old=old[old.tissue.eq('iPSC')].reset_index(drop=True)
    assert len(old)==12 and len(d)==11 and d.title.is_unique
    d['name']=d.file.str.extract(r'^GSM\d+_(.+)_hg38_GeneLevel_TPM_Expression\.txt\.gz$')[0]
    assert set(d.name)==set(d.title)
    assert all(fn.startswith(gsm+'_') for fn,gsm in zip(d.file,d.gsm))
    d['file_group']=d.name.str.split('_Bioreplicate_').str[0]
    d['group']=d.title.str.split('_Bioreplicate_').str[0]
    e=ena(folder,d,'PRJNA588040')
    counts=e.groupby('sample_alias').read_count.sum()
    assert d['culture condition'].nunique()==1
    d['ena_reads']=d.gsm.map(counts)
    olddata,x,_,_=load(cache)
    v={tag:[] for tag in FIELDS.values()}
    with tarfile.open(checked(folder,'GSE140015_RAW.tar')) as t:
        assert set(t.getnames())==set(d.file)
        for fn in d.file:
            y=pd.read_csv(t.extractfile(fn),compression='gzip',sep='\t',keep_default_na=False,
                          usecols=COLS+list(FIELDS),dtype={'Chromosome':str})
            assert y['Gene ID'].is_unique and set(y['Gene ID'])==set(olddata.index)
            y=y.set_index('Gene ID').loc[olddata.index]
            assert abs(y.TPM.sum()-1e6)<.05
            for key,val in FIELDS.items():
                v[val].append(y[key].to_numpy(float))
    v={k:np.array(a).T for k,a in v.items()}
    assert all(np.isfinite(a).all() and (a>=0).all() for a in v.values())
    return d,e,old,v,x

def compare(d,old,v,x):
    fields=['tg','ug','te','ue','tj','uj','ti','ui']
    assert all(np.array_equal(a,np.rint(a)) for a in [v[k] for k in fields])
    # Integer read counts for the same 60,448 annotated genes. No identities inferred.
    by_field={k:np.array([[(a==b).sum() for b in x[k].T] for a in v[k].T]) for k in fields+['tpm']}
    exact=np.logical_and.reduce([by_field[k]==v[k].shape[0] for k in fields])
    correlation=np.corrcoef(np.log2(np.c_[v['te'],x['te']]+1).T)[:len(d),len(d):]
    matched=exact.any(1)
    assert (exact.sum(1)<=1).all() and (exact.sum(0)<=1).all()
    stats=[]
    for k,j in by_field.items():
        stats.append(dict(field=k,genes=v[k].shape[0],file_pairs=j.size,identical=(j==v[k].shape[0]).sum(),
            nonexact_median_equal_entries=np.median(j[~exact]),nonexact_max_equal_entries=j[~exact].max()))
    # Aggregate checks on the grouping fields only.
    rows=[]
    for name,grp in [('title','group'),('file','file_group')]:
        for cat in sorted(d[grp].unique()):
            use=d[grp]==cat
            ix=exact[use.to_numpy()].any(0)
            rows.append(dict(key=name,group=cat,n=use.sum(),exact_all_counts=ix.sum(),
              exact_also_tpm=(exact[use.to_numpy()]&(by_field['tpm'][use.to_numpy()]==v['tpm'].shape[0])).sum(),
              hits_in_prior_controls=old.loc[ix,'sample group'].eq('Control').sum(),
              hits_in_prior_cases=old.loc[ix,'sample group'].eq('SBMA').sum(),
              hits_in_prior_DHT=old.loc[ix,'culture condition'].eq('DHT').sum(),
              median_top_correlation=np.median(correlation[use.to_numpy()].max(1))))
    return stats,rows,exact

def effects(d,v,cache):
    genes,x,y,ids=common(cache)
    rows=[]
    sw=d.set_index('title')
    for scheme,grp in [('sample_title','group'),('filename','file_group')]:
        labels=d.title if scheme=='sample_title' else d.name
        donors=sw.loc[labels,'donor'].to_numpy()
        def aggregate(u,group):
            use=d[grp].eq(group).to_numpy()
            sub=u[:,use]
            cat=donors[use]
            return np.stack([sub[:,cat==key].mean(1) for key in sorted(set(cat))],axis=1)
        for assay in ['tpm','te','tj','ti']:
            z=center(np.log2(v[assay][ids]+(.5 if assay=='tpm' else 1)),genes.main.to_numpy())
            ctrl=aggregate(z,'Control')
            case=aggregate(z,'SBMA')
            ko=aggregate(z,'AR_KO')
            assert (ctrl.shape[1],case.shape[1],ko.shape[1])==(2,3,1)
            queries={s:[s] for s in PR}
            for label,names in dict(queries,**CONTEXT).items():
                ok=genes.key.isin(names).to_numpy()
                if not ok.any():continue
                a,b,c=[q[ok].mean(0) for q in [case,ctrl,ko]]
                rows.append(dict(scenario=scheme,assay=assay,key=label,n=ok.sum(),
                      case_control=2**(a.mean()-b.mean()),case_ko=2**(a.mean()-c.mean()),
                      ko_control=2**(c.mean()-b.mean()),
                      min_case_control=2**(a.min()-b.max()),max_case_control=2**(a.max()-b.min())))
    return rows

def run(folder,prior,cache,out):
    d,e,old,v,x=read(folder,prior,cache)
    stats,rows,exact=compare(d,old,v,x)
    data=[]
    for key in ['title','name']:
        # Evaluate each entire key. File suffixes and GEO prefixes are never silently mixed.
        order=d.set_index('title').loc[d[key]].reset_index()
        line=order['author reference id_2'].to_numpy()
        prior=old['author reference id'].to_numpy()
        mapped=order.ena_reads.to_numpy()
        for name,target in [('total_gene',v['tg'].sum(0)),('total_exon',v['te'].sum(0))]:
            data.append(dict(label=key,class_total=name,series_samples=len(d),runs=len(e),
                titles_equal_filename=(d.title==d.name).sum(),groups_equal=(d.group==d.file_group).sum(),
                same_reference_label_count=len(set(line)&set(prior)),line_labels=len(set(line)),prior_lines=len(set(prior)),
                exact_read_columns=exact.any(1).sum(),min_ratio=(target/mapped).min(),max_ratio=(target/mapped).max(),
                ratio_cv=(target/mapped).std()/(target/mapped).mean(),correlation=np.corrcoef(target,mapped)[0,1]))
    save(out,'overlap_assignment',data)
    save(out,'overlap_fields',stats)
    save(out,'overlap_groups',rows)
    save(out,'overlap_sensitivity',effects(d,v,cache))

if __name__=='__main__':
    run(*sys.argv[1:])
