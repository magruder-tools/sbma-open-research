"""No-network B03 and B04 validation. Pass a directory containing aggregate tables or use 'results'."""
from pathlib import Path
import json,sys
import numpy as np
import pandas as pd
from b03_mock import score
from b03_core import weight,geometry,gram

def direct_checks():
    # Independent brute-force implementation of off-diagonal distances on a small synthetic panel.
    rng=np.random.default_rng(421)
    g=np.repeat(['26_M','26_W','52_M','52_W','52_ASO'],[2,3,3,4,6])
    x=rng.normal(size=(len(g),31))
    _,_,u=geometry(gram(x),weight(g))
    q=[x[g==label] for label in ['26_M','26_W','52_M','52_W','52_ASO']]
    def same(a):return np.mean([r@s for i,r in enumerate(a) for j,s in enumerate(a) if i!=j])/a.shape[1]
    def compare(a,b):return same(a)+same(b)-2*np.mean([r@s for r in a for s in b])/a.shape[1]
    for i in range(len(q)):
        for j in range(i):assert np.isclose(u[i,j],compare(q[i],q[j]))
    z=rng.normal(size=(2,3,2,3,31))
    for k in ['Y','G']:
        v=score(z,k)
        for i,j in np.ndindex(v.shape):
            a,b,c=np.transpose(z[i,:,j],(1,0,2))
            want=same(a-c)-same(a-b) if k=='Y' else same(b-c)-same(a-c)
            assert np.isclose(v[i,j],want)

def main(p):
    def read(name):return pd.read_csv(p/(name+'.tsv'),sep='\t')
    def r(name):return read('B03_'+name)
    def motor(x):return x[x.cell=='MN_Chat'].iloc[0]
    def obj(name):return json.loads((p/(name+'.json')).read_text())
    inp=obj('B03_input_digests')
    assert inp['data_int32_le_sha256']=='ef9e3e9619c2630fa0bbb3521e4ecb3917566aa8fa398ec93bd2c83217b7ce81'
    assert inp['indices_int32_le_sha256']=='0b358619e26b7f42d194231a265cb72d8c20b003108e44b228bde0e6cf783477'
    assert inp['indptr_int32_le_sha256']=='3ef15a84333e6e4653a370b647fe0149d467368b9632ed5da919d9bd6d5952cf'
    assert inp['gene_order_utf8_sha256']=='1824cbf938ebdc19760f857b0c608f1ce0b04963bcedf04ec10c6923fc4d9e95'
    assert inp['obs_animal_type_order_sha256']=='ed4b158e6a7e8ac7d96809fcad2ab1199354cad065be54577c638916b1640f89'
    mouse=r('mouse_qc')
    assert mouse[mouse.subset=='all'].nuclei.sum()==75870
    assert list(mouse.query('subset=="MN_Chat" and group=="52_ASO"').sort_values('animal').nuclei)==[0,2,1,3,4,4]
    assert r('repeat_libraries').barcode_overlap.sum()==0
    assert r('group_qc').n_libraries.sum()==21
    assert r('cell_counts').set_index('type').loc['MN_Chat'].sum()==205
    ge=r('geometry')
    assert len(ge)==26 and ge.complete5.sum()==13
    def check_table(d,pos):
        assert len(d)==26
        assert list((d[['Y_pair','Y_centroid','Y_U','WT_age_U','G_U']]>0).sum())==pos
    check_table(ge,[3,19,26,26,0])
    for tr,pos in [('sqrt_cell',[14,19,26,23,0]),('detection500',[13,19,26,22,0]),
                   ('linear_CPM_cell',[20,21,22,6,14])]:
        check_table(r('per_nucleus').query('transform==@tr and features=="detected"'),pos)
    assert np.allclose(ge.G_U,2*ge.projection_U-ge.T52_M52_U)
    assert (ge.G_U_loo_max<0).all()
    assert np.isclose(motor(ge).Y_U,.310253939)
    b=r('balanced')
    assert (b.cells_Y_U_median>0).all() and (b.umi_Y_U_median>0).all()
    assert (b.cells_G_U_median<0).all() and (b.umi_G_U_median<0).all()
    assert (b.cells_Y_U_fraction_positive>=.95).sum()==12
    assert (b.umi_Y_U_fraction_positive>=.95).sum()==25
    assert (b.mock_unequal_median>0).sum()==26 and (b.mock_equal_median>0).sum()==12
    assert np.isclose(motor(b).cells_Y_U_fraction_positive,.85)
    assert np.isclose(motor(b).umi_Y_U_fraction_positive,1.)
    axis=r('axes').query('features=="detected"')
    assert (axis.gain_loo_max<0).all() and (axis.common_alignment>0).all()
    assert (axis.query('transform=="sqrt_cell"').disease_alignment_loo_min>0).sum()==18
    u=motor(r('unimputed_support').query('contrast=="52_ASO_minus_52_M"'))
    assert (u.n_genes,u.concordant_sqrt_equal_mouse,u.zero_both,u.zero_higher)==(2286,2179,0,4)
    h=r('projection_checks').query('cell=="MN_Chat" and drop==0').set_index('transform')
    assert list(h.loc['sqrt_cell',['separation_positive_folds','centroid_gain_positive_folds','mean_individual_gain_positive_folds']])==[9,7,4]
    assert h.loc['detection500','separation_positive_folds']==2
    assert h.loc['log_CPM','separation_positive_folds']==5
    f=r('motor_omission').set_index('omitted')
    assert f.loc['Malat1','positive_separation_folds']==2 and f.loc['Malat1','positive_gain_folds']==1
    assert np.isclose(r('motor_influence').iloc[0].share_of_absolute_separation,.7489481)
    x=r('abundance').query('transform=="linear_CPM_cell"')
    assert (x.query('gain>0').maximum_absolute_contribution_gene=='Malat1').all()
    assert (x.gain_without_Malat1>0).sum()==1 and (x.gain_reclose_top5>0).sum()==0
    t=r('within_mouse').query('transform=="sqrt_cell"')
    assert (len(t),(t.dot_WT_age>0).sum(),(t.dot_single_M_minus_T>0).sum())==(73,61,35)
    assert len(r('gene_scale').query('gene=="Malat1" and complete5 and larger_than_disease>=2'))==9
    mock=r('same_donor_summary').query('subset=="evaluable" and balance=="unequal"')
    for metric,transform,n in [('Y','log_CPM',26),('G','log_CPM',0),('Y','sqrt_cell',15),('G','sqrt_cell',17)]:
        assert mock.query('metric==@metric and transform==@transform').positive_median.iloc[0]==n
    c=r('composition').query('reference=="52_M" and denominator=="neurons"')
    assert list(c[c.strict_lower | c.strict_higher].cell)==['MN_Chat']
    y=r('composition_sensitivity').query('reference=="52_M" and denominator=="neurons"')
    assert np.isclose(y.loc[y.method=='equal_observed','fraction_mean_negative'].iloc[0],.78679)
    f=read('B04_reconciliation')
    assert len(f)==336 and f.S11.notna().sum()==224 and f.S11_minus_rows.abs().sum()==0
    assert (f.summary_minus_rows!=0).sum()==18 and f.gene_rows.sum()==256313
    assert obj('B04_check')['rows_duplicate_across_DW_tabs']==17387
    print('B03 and B04 numeric and matrix checks passed.')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without the Python -O flag.')
    direct_checks()
    main(Path(sys.argv[1] if len(sys.argv)>1 else 'results'))
