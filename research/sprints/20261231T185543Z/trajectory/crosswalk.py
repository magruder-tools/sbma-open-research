"""Standalone derived table of all rows passing the reconstructed selection.
The estimates here come only from refitting the full public counts. The numeric
columns in the original workbook play no part in selecting or estimating them.
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from compare_fit import fitted
from supplement import primary
from source import save

def run(source,local,out):
    m=pd.read_csv(Path(out)/'supplement_rows.csv')
    for group,d in primary(source):
        fits=fitted(local,group,'nonzero')
        fit=fits.loc[(fits.padj<.05)&(fits.log2FoldChange.abs()>.6)].copy()
        fit=fit[['baseMean','log2FoldChange','lfcSE','stat','pvalue','padj']]
        fit['magnitude_rank']=fit.log2FoldChange.abs().rank(ascending=False,method='min').astype(int)
        fit['label_type']=np.where(fit.index.str.fullmatch(r'ENSG\d{11}'),'stable_id','symbol')
        fit['effect_direction']=np.where(fit.log2FoldChange>0,'higher_corrected','lower_corrected')
        fit['row_with_name']=pd.array(pd.Series(np.arange(2,len(d)+2),index=d.index).reindex(fit.index),dtype='Int64')
        sub=m[m.arm==group].set_index('matching_name_in_row').numeric_row
        fit['row_with_numbers']=pd.array(fit.row_with_name.map(sub),dtype='Int64')
        fit['comparison']='name_not_in_list'
        ok=fit.row_with_name.notna()
        fit.loc[ok,'comparison']='different_row'
        fit.loc[ok&(fit.row_with_name==fit.row_with_numbers),'comparison']='same_row'
        # Verify against workbook after estimation, selection and joining.
        loc=fit.row_with_numbers[ok].to_numpy(int)-2
        assert len(set(loc))==len(loc)==len(d)
        for k in ['log2FoldChange','lfcSE','stat','pvalue','padj']:
            expected=d[k].to_numpy()[loc]
            assert np.max(abs(fit.loc[ok,k].to_numpy()/expected-1))<1.e-6
        assert (fit.label_type.eq('stable_id')==~ok).all()
        assert fit.shape[0]=={'SBMA':620,'SCA1':118}[group]
        fit=fit.rename(columns={'log2FoldChange':'log2_corrected_over_parental','stat':'wald',
                                'pvalue':'p_raw','padj':'p_adjusted','lfcSE':'se_log2',
                                'baseMean':'mean_normalized_count'})
        fit.index.name='geo_row_id'
        fit=fit.sort_index().reset_index()
        assert not fit.geo_row_id.str.match('^[=+@-]').any()
        save(out,'new_fit_'+group.lower(),fit)

if __name__=='__main__':
    run(*sys.argv[1:])
