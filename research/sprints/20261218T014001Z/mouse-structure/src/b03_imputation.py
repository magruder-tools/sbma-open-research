"""B03. Compare imputed lists to corrected UMI support, and descriptive group geometry.
No dataset in this script is independent of the published contrasts.
"""
from b03_core import *
from b04 import COMPARE
def summarize(cells):
    v=pd.DataFrame(cells)
    return v.groupby(['gene_set','weighting']).agg(n=('cell','size'),younger_mutant=('Y_corr',lambda x:int((x>0).sum())),
           younger_WT=('WT_age_corr',lambda x:int((x>0).sum())),
           gain_toward_old_WT=('G_corr',lambda x:int((x>0).sum())),
           younger_mutant_sse=('Y_sse',lambda x:int((x>0).sum())),
           younger_WT_sse=('WT_age_sse',lambda x:int((x>0).sum())),
           gain_toward_old_WT_sse=('G_sse',lambda x:int((x>0).sum()))).reset_index()
def main(a):
    d,genes=readmeta(a);idx=pd.Index(genes)
    s=pd.read_csv(a.inputs/'s2_filtered.tsv.gz',sep='\t',keep_default_na=False)
    evidence=[];curves=[]
    for typ in sorted(d.type.unique()):
        f=a.inputs/'b03'/(typ+'.npz')
        if not f.exists():continue
        dat=np.load(f)
        g=dat['groups'];c=dat['counts'];r=dat['cell'].astype(float);n=dat['sizes']
        cpm=normalize(c)
        sel=s[s.cell==typ]
        for contrast in COMPARE:
            part=sel[sel.contrast==contrast];ix=idx.get_indexer(part.gene)
            if not len(ix):continue
            assert (ix>=0).all()
            sign=np.where(part.direction.values=='up',1,-1)
            l1,l2=contrast.split('_minus_')
            i=g==l1;j=g==l2
            t1=c[i][:,ix];t2=c[j][:,ix]
            upper=np.where(sign>0,t1.sum(axis=0),t2.sum(axis=0))
            lower=np.where(sign>0,t2.sum(axis=0),t1.sum(axis=0))
            animals=np.where(sign>0,(t1>0).sum(axis=0),(t2>0).sum(axis=0))
            expr=(r[i][:,ix].mean(axis=0)-r[j][:,ix].mean(axis=0))*sign
            avg=(np.average(r[i][:,ix],axis=0,weights=n[i])-np.average(r[j][:,ix],axis=0,weights=n[j]))*sign
            bulk=(cpm[i][:,ix].mean(axis=0)-cpm[j][:,ix].mean(axis=0))*sign
            evidence.append(dict(cell=typ,contrast=contrast,n_genes=len(ix),n_left_mice=i.sum(),n_right_mice=j.sum(),
               nuclei_left=n[i].sum(),nuclei_right=n[j].sum(),zero_both=int(((upper+lower)==0).sum()),
               zero_higher=int((upper==0).sum()),less_than_two_mice_higher=int((animals<2).sum()),
               concordant_sqrt_equal_mouse=int((expr>0).sum()),concordant_sqrt_equal_nucleus=int((avg>0).sum()),
               concordant_bulk_cpm_equal_mouse=int((bulk>0).sum()),
               fraction_sqrt_equal_mouse=float((expr>0).mean()),fraction_sqrt_equal_nucleus=float((avg>0).mean()),
               median_umi_higher=float(np.median(upper)),median_umi_lower=float(np.median(lower))))
        for feat,ix in [('all',np.arange(len(genes))),('selected_52M_52W',idx.get_indexer(sel.gene[sel.contrast==COMPARE[1]]))]:
            if len(ix)<2:continue
            for weighting,w in [('nucleus',n),('mouse',np.ones(len(g)))]:
                z=np.vstack([np.average(r[g==q][:,ix],axis=0,weights=w[g==q]) for q in GROUPS])
                corr=1.-np.corrcoef(z)
                eu=stats_module_distance(z)
                out=dict(cell=typ,gene_set=feat,weighting=weighting,n_genes=len(ix))
                for label,k in [('corr',corr),('sse',eu)]:
                    out['Y_'+label]=k[T,M]-k[T,Y]
                    out['WT_age_'+label]=k[T,W]-k[T,V]
                    out['G_'+label]=k[M,W]-k[T,W]
                    out['T_vs_M52_'+label]=k[T,M];out['T_vs_M26_'+label]=k[T,Y]
                curves.append(out)
    write(a,'B03_unimputed_support',evidence)
    write(a,'B03_correlation_distances',curves)
    write(a,'B03_correlation_summary',summarize(curves))
    df=pd.DataFrame(evidence)
    totals=df.groupby('contrast').agg(types=('cell','size'),listed=('n_genes','sum'),
      zero_both=('zero_both','sum'),zero_higher=('zero_higher','sum'),less_than_two_mice_higher=('less_than_two_mice_higher','sum'),
      sqrt_equal_mouse=('concordant_sqrt_equal_mouse','sum'),sqrt_equal_nucleus=('concordant_sqrt_equal_nucleus','sum'),
      bulk_cpm_equal_mouse=('concordant_bulk_cpm_equal_mouse','sum')).reset_index()
    write(a,'B03_unimputed_summary',totals)
def stats_module_distance(z):
    from scipy.spatial.distance import cdist
    return cdist(z,z,'sqeuclidean')/z.shape[1]
if __name__=='__main__':main(args())
