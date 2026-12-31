"""Compare DESeq2 estimates with S1/S2 in two row conventions. Aggregate diagnostics."""
from pathlib import Path
import sys,numpy as np,pandas as pd
from scipy.stats import spearmanr
from collections import defaultdict
from source import save,checked
from related import PR,CONTEXT
from supplement import primary,EXTRA
from counter import geneinfo

def fitted(root,arm,method):
    path=Path(root)/(arm+'_'+method+'.tsv')
    f=pd.read_table(path,index_col='id',keep_default_na=False,na_values={k:['NA'] for k in
        ['baseMean','log2FoldChange','lfcSE','stat','pvalue','padj','padj05','padj_unfiltered']})
    assert f.index.is_unique
    return f

def run(source,local,extra,out):
    res=defaultdict(list)
    im=geneinfo(extra)
    for arm,d in primary(source):
        mp=pd.read_csv(Path(out)/'supplement_rows.csv')
        mp=mp[mp.arm.eq(arm)]
        assert np.array_equal(mp.numeric_row,np.arange(len(d))+2)
        mapto=mp.matching_name_in_row.to_numpy(int)-2
        for method in ['original','nonzero','total10','ncbi']:
            f=fitted(local,arm,method)
            hdr=dict(arm=arm,count_set=method)
            if method=='ncbi':
                ids=im.reindex(f.index).symbol
                # Keep all genes in the fitted model and global counts. Match unique names only.
                ii=ids.notna()&~ids.duplicated(keep=False)&ids.ne('-')
                names=ids[ii].to_numpy()
                g=f[ii].set_axis(names)
            else:g=f
            t=g.reindex(d.index)
            for name in ['padj','padj05','padj_unfiltered']:
                for effect in [0,np.log2(1.5),.6,1]:
                    inlist=(f[name]<.05)&(f.log2FoldChange.abs()>effect)
                    hits=(t[name]<.05)&(t.log2FoldChange.abs()>effect)
                    tot=inlist.sum()
                    res['refit_lists'].append(dict(**hdr,adjustment=name,absolute_log2_above=effect,
                           fit_rows=len(f),p_valid=f.pvalue.notna().sum(),padj_valid=f[name].notna().sum(),
                           selected=tot,higher=(inlist&(f.log2FoldChange>0)).sum(),lower=(inlist&(f.log2FoldChange<0)).sum(),
                           printed_rows=len(d),mapped_rows=d.index.isin(g.index).sum(),intersection=hits.sum(),
                           additional_or_unmapped=tot-hits.sum(),not_recovered=len(t)-hits.sum()))
            for key,idx in [('printed',np.arange(len(t))),('by_counts',mapto)]:
                for block,s in [('all',np.ones(len(t),bool)),('positive',d.log2FoldChange>0),('negative',d.log2FoldChange<0)]:
                    for fld in ['log2FoldChange','lfcSE','stat','pvalue','padj','padj05','padj_unfiltered']:
                        v=d['padj' if fld.startswith('padj') else fld].to_numpy()
                        u=t[fld].to_numpy()[idx]
                        ok=np.isfinite(v)&np.isfinite(u)&np.asarray(s)
                        a=v[ok];b=u[ok]
                        diff=np.abs(b-a)
                        rel=diff/np.maximum(np.abs(a),1.e-300)
                        res['refit_diagnostics'].append(dict(**hdr,mapping=key,block=block,field=fld,n=len(diff),
                               max_abs=diff.max(),median_abs=np.median(diff),max_relative=rel.max(),median_relative=np.median(rel),
                               rel_at_most_one_in_million=(rel<=1.e-6).sum(),rel_below_1pct=(rel<=.01).sum(),
                               same_sign=(np.sign(a)==np.sign(b)).sum(),rho=spearmanr(a,b).statistic))
            for gene in dict.fromkeys(PR+sum(CONTEXT.values(),[])+EXTRA+['SDHAP3','ENSG00000291079']):
                r=dict(**hdr,gene=gene,listed=gene in d.index,available=gene in g.index)
                if r['available']:
                    z=g.loc[gene]
                    r.update(z.to_dict())
                    r.update(parental_over_corrected=2**(-z.log2FoldChange),
                        ratio_lo=2**(-z.log2FoldChange-1.95996398454*z.lfcSE),
                        ratio_hi=2**(-z.log2FoldChange+1.95996398454*z.lfcSE))
                res['refit_targets'].append(r)
            if method in ['original','nonzero']:
                for name in ['padj','padj05','padj_unfiltered']:
                    chosen=f[(f[name]<.05)&(f.log2FoldChange.abs()>.6)]
                    other=chosen.index.difference(d.index)
                    missing=d.index.difference(chosen.index)
                    for which,ls in [('additional',other),('unrecovered',missing)]:
                        res['refit_difference'].append(dict(**hdr,adjustment=name,comparison=which,rows=len(ls),
                              stable_id_labels=ls.str.match(r'^ENSG\d{11}$').sum(),symbol_labels=(~ls.str.match(r'^ENSG\d{11}$')).sum(),
                              positive=(f.loc[ls,'log2FoldChange']>0).sum(),negative=(f.loc[ls,'log2FoldChange']<0).sum(),
                              min_abs_effect=f.loc[ls,'log2FoldChange'].abs().min(),max_abs_effect=f.loc[ls,'log2FoldChange'].abs().max()))
    for k,a in res.items():save(out,k,a)
if __name__=='__main__':
    run(*sys.argv[1:])
