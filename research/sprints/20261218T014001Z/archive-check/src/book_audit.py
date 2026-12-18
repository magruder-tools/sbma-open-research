"""Reconstruct published list membership and test literal fold proximity to the labeled comparator."""
from paired_identity import *
def main(a):
    raw,q,sf,s1=inputs(a)
    tables=[v.set_index('ensembl_gene_id') for v in s1.values()]
    mw,tw,tm,rescue,extra=tables
    assert all(x.index.is_unique for x in tables)
    ab=mw.index.intersection(tm.index)
    pair=ab[(mw.log2FoldChange[ab]*tm.log2FoldChange[ab])<0]
    assert set(pair)==set(rescue.index)
    labels=np.where(rescue.index.isin(tw.index),'Partially rescued','Totally rescued')
    conflicts=[]
    for i,actual,stated in zip(rescue.index,labels,rescue.rescued_condition):
        if actual==stated:continue
        conflicts.append(dict(gene_id=i,symbol=rescue.Symbol[i],list_definition=actual,source=stated,
             rescue_row=rescue.index.get_loc(i)+2,amiR_WT_row=tw.index.get_loc(i)+2,
             AR_vs_WT=mw.log2FoldChange[i],amiR_vs_AR=tm.log2FoldChange[i],amiR_vs_WT=tw.log2FoldChange[i],
             amiR_vs_WT_padj=tw.padj[i]))
    save(a,'rescue_exceptions',conflicts)
    groups={'WT':q.iloc[:,:4].mean(axis=1),'AR':q.iloc[:,4:7].mean(axis=1),'amiR':q.iloc[:,7:].mean(axis=1)}
    rows=[];sample=[]
    for cls,d in rescue.groupby('rescued_condition'):
        idx=d.index
        w,t,m=[groups[k][idx] for k in ['WT','amiR','AR']]
        for filter_name,ok in [('all',w>=0),('both_means_ge10',np.minimum(w,t)>=10)]:
            for add in [0.,1.]:
                xx=w[ok]+add;yy=t[ok]+add
                low=np.minimum(xx,yy);high=np.maximum(xx,yy)
                row=dict(classification=cls,restriction=filter_name,constant=add,n=len(xx),
                     any_zero=int((low==0).sum()),both_zero=int((high==0).sum()))
                for cutoff in [1.25,1.5,2.,4.]:
                    row['gap_ge_'+str(cutoff)]=int(((high>=low*cutoff)&(high>0)).sum())
                rows.append(row)
        for gene in ['Acta1','Myh4','Cdc45','Pvalb','Ckm','Myog','Chga','Chgb','Prmt6','Kdm1a','Tnnt3','Ttn']:
            for i in d[d.Symbol==gene].index:
                sample.append(dict(gene=gene,gene_id=i,classification=cls,WT=w[i],AR=m[i],amiR=t[i],
                       reported_AR_vs_WT=mw.log2FoldChange[i],reported_amiR_vs_AR=tm.log2FoldChange[i],
                       reported_amiR_vs_WT=tw.log2FoldChange.get(i,np.nan)))
    save(a,'rescue_proximity',rows)
    save(a,'rescue_examples',sample)
    ratios=[]
    for n,d in [('Acta1','Chgb'),('Myh4','Xist'),('Ddx3y','Xist'),('Ckm','Chga'),('Tnnt3','Mki67')]:
        i=extra[extra.Symbol==n].index[0];j=extra[extra.Symbol==d].index[0]
        r=q.loc[i]/q.loc[j]
        # extra baseMean pools untreated and treated samples; no individual comparator is reconstructed.
        ratio=extra.baseMean[i]/extra.baseMean[j]
        q1=2.**(extra.log2FoldChange[j]-extra.log2FoldChange[i])
        ratios.append(dict(numerator=n,denominator=d,WT_matrix_ratio_min=r.iloc[:4].min(),WT_matrix_ratio_max=r.iloc[:4].max(),
              WT_matrix_ratio_of_means=groups['WT'][i]/groups['WT'][j],
              extra_sheet_ratio_of_baseMeans=extra.baseMean[i]/extra.baseMean[j],
              extra_sheet_log2FC_numerator=extra.log2FoldChange[i],extra_sheet_log2FC_denominator=extra.log2FoldChange[j],
              simple_WT_ratio_min=ratio*min(1.,q1),simple_WT_ratio_max=ratio*max(1.,q1)))
    save(a,'alternate_WT_ratios',ratios)
    with (a.out/'workbook_counts.json').open('w') as f:
        json.dump(dict(n_primary_matrix=len(q),n_samples=q.shape[1],raw_reconstruction_max_abs=float(np.abs(q.mul(sf,axis=1)-raw).max().max()),
                       intersect_MW_TM=len(ab),opposite_MW_TM=len(pair),total_by_no_significant_hit=len(pair.difference(tw.index)),partial_by_significant_hit=len(pair.intersection(tw.index)),
                       total_source=int((rescue.rescued_condition=="Totally rescued").sum()),partial_source=int((rescue.rescued_condition=="Partially rescued").sum()),
                       additional_WT_table_rows=len(extra),min_additional_WT_table_adjusted_p=extra.padj.min()),f,indent=2)
        print(file=f)
if __name__=='__main__':main(arguments())
