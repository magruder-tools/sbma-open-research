"""GSE216372. Descriptive reanalysis of the published myofiber AR knockout workbook.
The fitted columns are read as deposited. This is not a re-fit or a new DEG test.
"""
import sys
from itertools import product
from scipy.stats import spearmanr
from shared import *

def run(folder,out):
    files=source(folder,{'GSE216372'})
    meta,_=table(files,'GSE216372')
    assert (meta.ch1_genotype.value_counts().to_dict()=={'ARskm-/y':4,'Control':4})
    p,=[v for k,v in files.items() if k.endswith('.xlsx')]
    x=pd.read_excel(p,engine='openpyxl',sheet_name='all_genes_all_samples_final_add')
    assert x.shape==(48709,33)
    assert list(x)[0]=='GeneID' and list(x)[-1]=='Genename'
    names=list(x.columns[1:9])
    assert all(v.startswith('WT_') for v in names[:4]) and all(v.startswith('ARKO_') for v in names[4:])
    assert all(x.columns[9+i]==name+'_normalized' for i,name in enumerate(names))
    assert all(x.columns[17+i].startswith(name+'_normalized_&_divided_by_gene_length') for i,name in enumerate(names))
    raw=x.iloc[:,1:9].to_numpy(dtype=float)
    norm=x.iloc[:,9:17].to_numpy(dtype=float)
    lng=x.iloc[:,17:25].to_numpy(dtype=float)
    assert np.isfinite(raw).all() and np.isfinite(norm).all()
    assert raw.min()>=0 and norm.min()>=0 and np.array_equal(raw==0,norm==0)
    length=x.Transcript_length.to_numpy(dtype=float)
    length_ok=np.isfinite(length)&(length>0)
    normalized_by_kb=np.divide(norm*1000,length[:,None],out=np.full_like(norm,np.nan),where=length_ok[:,None])
    cached=np.isfinite(lng)&np.isfinite(normalized_by_kb)
    length_error=np.abs(normalized_by_kb[cached]-lng[cached])
    if cached.any():assert np.allclose(normalized_by_kb[cached],lng[cached])
    norm_ratio=np.divide(norm,raw,out=np.full_like(norm,np.nan),where=raw>0)
    factors=np.nanmedian(norm_ratio,axis=0)
    maxerr=np.nanmax(abs(norm_ratio/factors-1))
    base=x.baseMean.to_numpy(dtype=float)
    fitt=x.log2FoldChange.to_numpy(dtype=float)
    assert np.allclose(base,norm.mean(axis=1),rtol=1e-5,atol=1e-7,equal_nan=True)
    c,k=norm[:,:4].mean(1),norm[:,4:].mean(1)
    keep=(c>=10)&(k>=10)&np.isfinite(fitt)
    obs=np.log2(k[keep]/c[keep])
    fit=fitt[keep]
    orient=spearmanr(obs,fit).statistic
    assert abs(orient)>.95
    print('matrix, unique symbols, max relative multiplier error, fit correlation',x.shape,x.Genename.nunique(),maxerr,orient,flush=True)
    assert maxerr<1e-5
    write(out,'loss_qc',[dict(records=len(x),unique_ids=x.GeneID.nunique(),unique_symbols=x.Genename.nunique(),
        positive_lengths=int(length_ok.sum()),cached_cells=int(cached.sum()),
        max_length_error=length_error.max() if cached.any() else np.nan,
        max_multiplier_error=maxerr,WT_factor_min=factors[:4].min(),WT_factor_max=factors[:4].max(),
        KO_factor_min=factors[4:].min(),KO_factor_max=factors[4:].max(),compared_fits=len(obs),
        spearman_KO_vs_WT=orient,median_abs_log2_fit_deviation=np.median(np.abs(fit*np.sign(orient)-obs)))])
    targets={g:x.index[x.Genename.str.upper()==g.upper()].tolist() for g in TARGETS}
    for g in ['Sln',*DEN]:assert len(targets[g])==1
    counts=[];ratios=[];signals=[]
    for g,idx in targets.items():
        if not idx:
            counts.append(dict(gene=g,found=0))
            continue
        for j in idx:
            counts.append(dict(gene=g,found=len(idx),stable_id=x.GeneID.iloc[j],
                    raw_sum_WT=raw[j,:4].sum(),raw_sum_KO=raw[j,4:].sum(),
                    min_raw_WT=raw[j,:4].min(),min_raw_KO=raw[j,4:].min(),
                    positive_WT=(raw[j,:4]>0).sum(),positive_KO=(raw[j,4:]>0).sum(),
                    length=length[j],length_positive=length_ok[j],
                    fit_as_deposited=fitt[j],p_adj_as_deposited=x.padj.iloc[j]))
    write(out,'loss_counts',counts)
    for scale,v in [('normalized',norm),('per_kb',normalized_by_kb),('CPM',raw*1e6/raw.sum(0)),('raw',raw)]:
        for g,idx in targets.items():
            if len(idx)!=1:continue
            a=v[idx[0],4:];b=v[idx[0],:4]
            pos,tie,total=ordering(a,b)
            signals.append(dict(scale=scale,gene=g,mean_WT=b.mean(),mean_KO=a.mean(),
                 fold=a.mean()/b.mean() if b.mean()>0 else np.nan,
                 KO_higher=pos,ties=tie,comparisons=total))
        for div in DEN:
            j=[targets[g][0] for g in ['Sln',div]]
            a,b=v[j,4:],v[j,:4]
            drop=[ratio_fold(np.delete(a,i,axis=1),np.delete(b,k,axis=1)) for i,k in product(range(4),repeat=2)]
            low,high,finite=bounds(drop)
            def r(m):
                return np.divide(m[0],m[1],out=np.full(4,np.nan),where=m[1]>0)
            u,z=r(a),r(b)
            pos,tie,total=ordering(u,z)
            geo=np.exp(np.log(u).mean()-np.log(z).mean()) if min(a.min(),b.min())>0 else np.nan
            row=dict(scale=scale,divisor=div,fold=ratio_fold(a,b),geometric=geo,
                    omit_min=low,omit_max=high,omit_finite=finite,KO_higher=pos,ties=tie,comparisons=total)
            for off in [.1,.5,1,5]:row['plus_'+str(off).replace('.','_')]=ratio_fold(a+off,b+off)
            ratios.append(row)
    write(out,'loss_ratios',ratios)
    write(out,'loss_signals',signals)
    for d in DEN:
        folds=[q['fold'] for q in ratios if q['divisor']==d and q['scale'] in ('normalized','per_kb')]
        assert np.allclose(*folds,equal_nan=True)
    print('loss comparisons saved',flush=True)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable checks')
    run(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else HERE/'results')
