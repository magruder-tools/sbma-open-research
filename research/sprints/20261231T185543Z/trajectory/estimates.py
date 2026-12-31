"""Audit the selected human and mouse CSV files, without resolving raw sample assignments."""
from pathlib import Path
from itertools import combinations
import sys
import numpy as np
import pandas as pd
from scipy.stats import chi2, norm, spearmanr
from source import checked, save

HST=['iPSC','d7','d14','d21','d28T']
MST=['3m','12m','18m']
CAND='KCNIP4 NRXN3 CNTNAP2 ASIC2 NALF1 GRIP1 AR MID1 FAM135B UTS2 CALCA CALCB VIP UCN UTS2B UTS2R CHMP7'.split()
SIX=CAND[:6]

def tables(folder):
    result={}
    for stage in HST+MST:
        human=stage in HST
        name=('ProcessedData_'+stage+'.csv') if human else stage+'_LCM-MN_AR100vsAr20_Sig.csv'
        d=pd.read_csv(checked(folder,name),keep_default_na=False,encoding='utf-8-sig',
                      dtype={'ensembl_gene_id':str,'external_gene_name':str,'entrezgene_id':str})
        assert d.columns[:14].tolist()==('ensembl_gene_id external_gene_name entrezgene_id description chromosome_name strand '
             'transcript_start transcript_end baseMean log2FoldChange lfcSE stat pvalue padj').split()
        d=d.rename(columns={'ensembl_gene_id':'id','external_gene_name':'symbol','entrezgene_id':'entrez','log2FoldChange':'beta','lfcSE':'se'})
        d['valid']=d.id.str.fullmatch(('ENSG' if human else 'ENSMUSG')+r'\d{11}')
        assert d.loc[d.valid,'id'].is_unique
        assert d.loc[~d.valid,'id'].str.fullmatch(r'NA(?:\.\d+)?').all()
        assert np.isfinite(d[['baseMean','beta','se','stat','pvalue','padj']]).all().all()
        assert d.se.gt(0).all() and d.pvalue.gt(0).all() and d.padj.between(0,1).all()
        d['ratio']=d.beta/d.se
        result[stage]=d
    return result

def checked_stats(mats,out):
    summary=[];shape=[];cross=[]
    for label,d in mats.items():
        h=label in HST
        p=d.pvalue
        z=d.ratio
        valid=d[d.valid]
        candidates={'signed_normal':2*norm.sf(d.stat.abs()),'beta_over_se_normal':2*norm.sf(z.abs())}
        if not h:
            for df in range(1,21):
                candidates['chi2_'+str(df)]=chi2.sf(d.stat,df)
        for key,calc in candidates.items():
            err=np.abs(calc/p-1)
            shape.append(dict(stage=label,candidate=key,n=len(d),relative_error_at_most_0051=(err<=.0051).sum(),
                         median_abs_relative_error=np.median(err),max_abs_relative_error=np.max(err),
                         max_abs_error=np.max(abs(calc-p))))
        summary.append(dict(stage=label,n=len(d),stable_ids=len(valid),missing_or_placeholder=len(d)-len(valid),
              unique_symbols=valid.symbol.nunique(),numeric_entrez=valid.entrez.str.fullmatch(r'\d+').sum(),
              min_p=p.min(),max_p=p.max(),max_padj=d.padj.max(),adj_ge_05=d.padj.ge(.05).sum(),
              positive=d.beta.gt(0).sum(),negative=d.beta.lt(0).sum(),
              neg_stat=d.stat.lt(0).sum(),max_abs_difference_stat_vs_ratio=(d.stat-z).abs().max(),
              abs_ratio_gt_196=z.abs().gt(1.96).sum(),abs_ratio_lt_1=z.abs().lt(1).sum(),
              abs_ratio_lt_01=z.abs().lt(.1).sum(),
              abs_ratio_gt_196_stable=valid.ratio.abs().gt(1.96).sum(),
              abs_ratio_lt_1_stable=valid.ratio.abs().lt(1).sum()))
    for species,stages in [('human',HST),('mouse',MST)]:
        for name1,name2 in combinations(stages,2):
            d,e=mats[name1],mats[name2]
            for rule in ['stable','row_label']:
                if rule=='row_label' and species!='mouse':continue
                a=(d[d.valid] if rule=='stable' else d).set_index('id')
                b=(e[e.valid] if rule=='stable' else e).set_index('id')
                assert a.index.is_unique and b.index.is_unique
                ids=a.index.intersection(b.index)
                x,y=a.loc[ids],b.loc[ids]
                if len(ids)==0:
                    cross.append(dict(species=species,first=name1,second=name2,rule=rule,n=0))
                    continue
                same={c+'_same':x[c].eq(y[c]).sum() for c in ['baseMean','stat','pvalue','padj','beta','se']}
                cross.append(dict(species=species,first=name1,second=name2,rule=rule,
                  n=len(ids),first_only=len(a)-len(ids),second_only=len(b)-len(ids),**same,
                  opposite_sign=(x.beta*y.beta<0).sum(),spearman_beta=spearmanr(x.beta,y.beta).statistic if len(ids)>1 else np.nan,
                  first_rows_at_or_below_second_max_p=a.pvalue.le(b.pvalue.max()).sum(),
                  second_rows_at_or_below_first_max_p=b.pvalue.le(a.pvalue.max()).sum()))
    save(out,'file_counts',summary)
    save(out,'distributions',shape)
    save(out,'shared_tests',cross)

def orthologs(folder):
    a=pd.read_table(checked(folder,'HOM_MouseHumanSequence.rpt'),dtype=str,keep_default_na=False)
    a=a.rename(columns={'NCBI Taxon ID':'tax','EntrezGene ID':'entrez','DB Class Key':'cl','Symbol':'symbol'})
    a=a[a.tax.isin(['9606','10090'])]
    a=a[a.entrez.str.fullmatch(r'\d+')]
    sizes=a.groupby(['cl','tax']).size().unstack().fillna(0)
    both=sizes.index[sizes.eq(1).all(axis=1)]
    a=a[a.cl.isin(both) & ~a.duplicated(['tax','entrez'],keep=False)]
    pair=a.set_index('cl')[['tax','symbol','entrez']]
    c=pair[pair.tax=='9606'].join(pair[pair.tax=='10090'],lsuffix='_h',rsuffix='_m',how='inner')
    assert c.index.is_unique and c.entrez_h.is_unique and c.entrez_m.is_unique
    return c

def lookup(folder,mats,out):
    pair=orthologs(folder)
    targets=pair[pair.symbol_h.isin(CAND)].set_index('symbol_h')
    assert sorted(targets.index)==sorted(CAND)
    rows=[]
    for label,d in mats.items():
        for g,row in targets.loc[CAND].iterrows():
            h=label in HST
            sym=g if h else row.symbol_m
            geneid=row.entrez_h if h else row.entrez_m
            ok=d.symbol.isin([sym]+(['FAM155A' if h else 'Fam155a'] if g=='NALF1' else []))
            num=d.entrez.eq(geneid)
            hits=d[ok|num]
            assert len(hits)<=1
            rec=dict(stage=label,gene=g,expected_symbol=sym,entrez=geneid,symbol_or_alias_hits=ok.sum(),
                numeric_hits=num.sum(),status='unreported' if hits.empty else 'listed')
            if len(hits):
                p=hits.iloc[0]
                assert p.valid
                rec.update(id=p.id,symbol=p.symbol,baseMean=p.baseMean,log2FC=p.beta,fold=2**p.beta,se=p.se,
                           estimate_over_se=p.ratio,stat=p.stat,pvalue=p.pvalue,padj=p.padj)
            rows.append(rec)
    save(out,'target_lookups',rows)

if __name__=='__main__':
    folder,out=sys.argv[1:]
    data=tables(folder)
    checked_stats(data,out)
    lookup(folder,data,out)
