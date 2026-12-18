"""Offline checks on the GSE193539 analysis tables."""
from pathlib import Path
import sys,json
import numpy as np
import pandas as pd

def verify(folder):
    def tab(name):return pd.read_csv(folder/(name+'.tsv'),sep='\t')
    def obj(name):return json.loads((folder/(name+'.json')).read_text())
    cross=tab('archive_crosswalk_R1')
    assert len(cross)==12 and cross.GSM.nunique()==12
    assert cross.prefix_total.sum()==1481568
    source=tab('source_filenames')
    assert np.array_equal(source.GSM,cross.GSM) and np.array_equal(source.matrix_match,cross.nominal_column)
    assert (tab('archive_overlap').common==0).all()
    rank=tab('partition_ranking')
    assert rank.iloc[0].WT==','.join(cross.nominal_column.iloc[:4])
    assert np.isclose(rank.training_MAE_equal_contrast.iloc[0],.03865363141)
    assert np.isclose(rank.training_MAE_equal_contrast.iloc[1],.7064410673)
    scores=tab('partition_checks').query('rank==1')
    assert np.array_equal(scores.matches,scores.genes)
    assert scores.query('subset=="all_genes"').matches.tolist()==[6583,6472,1129]
    assert scores.query('subset=="held_odd_all_counts_ge10"').genes.tolist()==[1471,1274,213]
    matches=tab('fingerprint_matches_R1')
    assert len(matches)==96 and matches.best_joint_nominal_match.all() and (matches.nominal==matches.best_individual).all()
    assert (matches.margin>0).all()
    wt=tab('marker_support_R1').query('arm=="WT"')
    assert wt.query('symbol=="Xist"').raw_CPM.min()>209
    assert wt.query('symbol=="Ddx3y"').raw_CPM.max()<.3
    assert wt.query('symbol=="Acta1"').prefix_matches.max()==7
    assert wt.query('symbol=="Chga"').prefix_matches.min()==193
    assert not tab('reporter_specificity').proteins_matching.any()
    first=tab('marker_summary').query('set=="first_8MiB"').set_index('arm')
    deeper=tab('replication_markers')
    q=deeper[deeper.series=='GSE193539']
    for group,base,test in [('WT',[483516,43,121],[1924326,194,444]),('AR100Q',[383623,1,1],[1520829,0,0]),
                            ('amiR',[614429,54,19],[2444439,244,76])]:
        assert first.loc[group,['reads','human_AR_2','GFP_18aa']].tolist()==base
        assert q[q.arm==group][['checked','human_AR_2','GFP_18aa']].sum().tolist()==test
    assert q.skipped.sum()==1481568
    assert q.query('arm=="WT"').human_Nterm_2.sum()==62
    assert q.query('arm=="WT"').human_Cterm_2.sum()==132
    assert (q.query('arm=="amiR"').GFP_18aa>0).sum()==4
    t=deeper.query('series=="GSE221480"')
    assert t.loc[t.arm.str.endswith('AR100Q'),'human_AR_2'].sum()==230
    assert t.loc[t.arm.str.endswith('WT'),'human_AR_2'].sum()==1
    assert t.GFP_18aa.sum()==0
    lengths=tab('matched_length_controls')
    assert len(lengths)==27
    assert lengths.query('series=="GSE221480"').muscle_CPM.min()>59000
    assert lengths.query('series=="GSE193539" and group=="WT"').muscle_CPM.max()<310
    u=tab('control_contrasts').query('metric=="NumReads"')
    assert list(u.direction_agreement)==[492,1155]
    assert tab('boundary_specificity').query('region.str.startswith("repeat")',engine='python')[['exact_matches','one_mismatch_matches']].sum().sum()==0
    fl=tab('repeat_flank_classes')
    assert fl.query('ref_or_alternative in ["L1","R1"]').changed_base_Q30.sum()==25
    assert fl.query('arm=="amiR" and ref_or_alternative=="L1"').samples.iloc[0]==5
    assert fl.query('arm=="WT"').observations.sum()==5
    assert fl.ge38.sum()==0
    assert tab('repeat_spanning').visible.tolist()==[24]
    assert len(tab('boundary_denominators'))==27
    assert len(tab('replication_ranges'))==75
    assert set(tab('repeat_unique_widths').width)=={20,24,28}
    rec=obj('workbook_counts')
    assert rec['opposite_MW_TM']==674 and rec['total_by_no_significant_hit']==276
    assert rec['partial_by_significant_hit']==398 and rec['total_source']==285 and rec['partial_source']==389
    e=tab('rescue_exceptions')
    assert len(e)==9 and (e.amiR_vs_WT_padj<.01).all() and (e.amiR_vs_WT.abs()>2).all()
    assert (e.AR_vs_WT*e.amiR_vs_WT<0).all()
    r=tab('rescue_proximity').query('classification=="Totally rescued" and restriction=="both_means_ge10" and constant==0').iloc[0]
    assert r.n==220 and r['gap_ge_2.0']==91
    print('Verified the 12-run crosswalk, marker and comparison checks, and workbook diagnostics.')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without the Python -O option')
    verify(Path(sys.argv[1]) if len(sys.argv)>1 else Path('results'))
