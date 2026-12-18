"""Summarize archival checks with per-group totals and sample-level ranges."""
from archive import *
import numpy as np
import pandas as pd
def main(a):
    def read(file):
        return pd.read_csv(a.out/(file+'.tsv'),sep='\t')
    original=read('reporter_support_R1').rename(columns={'reads':'checked'})
    article=read('archive_crosswalk_R1')
    groups={'no':'WT','Saline':'AR100Q','amiR LSD1 + PRMT6':'amiR'}
    original['series']='GSE193539'
    original['arm']=original.gsm.map(dict(zip(article.GSM,article.treatment.map(groups))))
    deeper=read('replication_markers')
    same=read('matched_length_controls').rename(columns={'reads':'checked','group':'arm'})
    values=[];individual=[]
    for label,q in [('first_8MiB',original),('additional_or_controls',deeper),('matched_101nt_first_8MiB',same)]:
        for (series,arm),p in q.groupby(['series','arm']):
            row=dict(set=label,series=series,arm=arm,n_libraries=len(p),reads=p.checked.sum())
            for m in ['human_AR_1','human_AR_2','mouse_Ar_2','GFP_18aa','GFP_30aa','human_Nterm_2','human_Cterm_2','both_species_2']:
                r=p[m]
                per=1.e6*r/p.checked
                row[m]=r.sum()
                row[m+'_per_million']=r.sum()*1.e6/p.checked.sum()
                row[m+'_detected']=(r>0).sum()
                row[m+'_min_per_million']=per.min()
                row[m+'_max_per_million']=per.max()
            values.append(row)
    pd.DataFrame(values).to_csv(a.out/'marker_summary.tsv',index=False,sep='\t',float_format='%.9g')
    full=read('marker_panels_R1')
    d=full.groupby(['panel','arm'])[['prefix_CPM','matrix_CPM']].agg(['min','max','median'])
    d.columns=['_'.join(z) for z in d.columns]
    d.reset_index().to_csv(a.out/'panel_summary.tsv',index=False,sep='\t',float_format='%.9g')
if __name__=='__main__':main(arguments())
