"""Compare the exact three published numeric contrasts to all legal count-column partitions."""
from archive import *
import pandas as pd, numpy as np
from scipy.stats import spearmanr
import itertools
def inputs(a):
    def counts(f):
        return pd.read_csv(a.inputs/f'GSE193539_{f}_gene_counts_matrix.txt.gz',index_col=0,sep='\t')
    x=counts('Raw');z=counts('Normalized')
    assert x.shape==(54232,12) and x.index.is_unique and x.index.equals(z.index) and x.columns.equals(z.columns)
    norm=np.exp2(z)-1
    sf=(x/norm).median()
    assert np.allclose(x.div(sf,axis=1),norm,atol=1e-7)
    s1=pd.read_excel(a.inputs/'36186_S1.xlsx',sheet_name=None)
    return x,norm,sf,s1
def save(a,name,d):pd.DataFrame(d).to_csv(a.out/f'{name}.tsv',sep='\t',index=False,float_format='%.10g')
def candidate_partitions():
    for wt in itertools.combinations(range(12),4):
        rem=sorted(set(range(12))-set(wt))
        for ar in itertools.combinations(rem,3):
            yield (wt,ar,tuple(sorted(set(rem)-set(ar))))
def name(cols,p):return ','.join(cols[list(p)])
def score(a,q,s1):
    # Analyze the three S1 intervention-related lists separately from the additionally supplied WT treatment table.
    comps=[(1,0),(2,0),(2,1)]
    label=list(s1)[:3];columns=q.columns.to_numpy()
    data=[]
    for tab in label:
        v=s1[tab].set_index('ensembl_gene_id')
        assert v.index.is_unique and v.index.isin(q.index).all()
        mat=q.loc[v.index].to_numpy()
        target=v.log2FoldChange.to_numpy()
        valid=(mat.min(axis=1)>=10)
        ident=np.array([int(k[7:]) for k in v.index])
        training=valid & ((ident%2)==0)
        held=valid & ((ident%2)==1)
        assert min(training.sum(),held.sum())>=10
        data.append((mat,target,training,held))
    cand=list(candidate_partitions())
    assert len(cand)==27720
    weights=np.zeros((len(cand),3,12))
    for i,part in enumerate(cand):
        for j,arm in enumerate(part):weights[i,j,list(arm)]=1/len(arm)
    scores=[]
    for (m,w),(mat,target,train,_) in zip(comps,data):
        errors=np.empty(len(cand))
        xx=mat[train].T
        yy=target[train]
        for i in range(0,len(cand),500):
            z=weights[i:i+500]
            l=np.log2((z[:,m,:]@xx)/(z[:,w,:]@xx))
            errors[i:i+len(z)]=np.abs(l-yy).mean(axis=1)
        scores.append(errors)
    scores=np.asarray(scores)
    order=np.argsort(scores.mean(axis=0))
    ranking=[]
    for rank,k in enumerate(order[:12]):
        w,m,t=cand[k]
        ranking.append(dict(rank=rank+1,WT=name(columns,w),AR100Q=name(columns,m),amiR=name(columns,t),
                training_MAE_equal_contrast=scores[:,k].mean(),M_W=scores[0,k],T_W=scores[1,k],T_M=scores[2,k]))
    save(a,'partition_ranking',ranking)
    results=[];summary=[]
    for rank,k in enumerate(order[:2]):
        for tab,(m,w),(mat,target,train,held) in zip(label,comps,data):
            mm=mat[:,cand[k][m]].mean(1);ww=mat[:,cand[k][w]].mean(1)
            pred=np.log2((mm+1e-6)/(ww+1e-6))
            for mask,desc in [(train,'train_even_all_counts_ge10'),(held,'held_odd_all_counts_ge10'),
                              (np.ones(len(target),bool),'all_genes'),(np.minimum(mm,ww)>0,'both_means_nonzero')]:
                difference=np.abs(pred[mask]-target[mask])
                results.append(dict(rank=rank+1,tab=tab,subset=desc,genes=mask.sum(),
                  matches=int((np.sign(pred[mask])==np.sign(target[mask])).sum()),
                  direction_fraction=(np.sign(pred[mask])==np.sign(target[mask])).mean(),
                  median_abs_difference=np.median(difference),p95_abs_difference=np.quantile(difference,.95),
                  spearman=spearmanr(pred[mask],target[mask]).statistic))
            if rank==0:
                summary.append(dict(tab=tab,n=len(target),up=int((target>0).sum()),down=int((target<0).sum()),
                    n_abs_le_two=int((np.abs(target)<=2).sum()),n_padj_ge_001=int((s1[tab].padj>=.01).sum())))
    save(a,'partition_checks',results)
    save(a,'contrast_counts',summary)
    return cand[order[0]]
def main(a):
    x,q,sf,s1=inputs(a)
    save(a,'matrix_columns',pd.DataFrame(dict(column=x.columns,counts=x.sum().values,expressed_genes=(x>0).sum().values,
                      factor_raw_div_expm1_log2=sf.values)))
    fit=score(a,q,s1)
    print('Best partition',fit)
if __name__=='__main__':main(arguments())
