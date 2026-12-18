"""Descriptive decomposition of low recovered motor-nucleus counts by retained denominator."""
from common import *
def main(a):
    q=pd.read_excel(source(a,'s010.xlsx'),header=3).iloc[:18]
    assert q.columns[5]=='MN_Chat' and q.columns[21]=='VI_Slc6a5'
    qc=pd.read_csv(a.out/'B03_mouse_qc.tsv',sep='\t').query('subset=="all"').set_index('animal')
    q=q.set_index('sample ID');q.index=q.index.astype(int)
    assert np.array_equal(q.iloc[:,4:].sum(axis=1),qc.loc[q.index,'nuclei'])
    out=pd.DataFrame(dict(group=qc.loc[q.index,'group'],MN=q.MN_Chat,
                         neurons=q.iloc[:,4:21].sum(axis=1),all_retained=q.iloc[:,4:].sum(axis=1)))
    out.index.name='animal'
    for den in ['all_retained','neurons']:out['MN_fraction_'+den]=out.MN/out[den]
    write(a,'B03_motor_yield',out.reset_index())
    summaries=[];tests=[]
    for den in ['all_retained','neurons']:
        x='MN_fraction_'+den
        for arm,d in out.groupby('group'):
            summaries.append(dict(reference=den,group=arm,n=len(d),motor=d.MN.sum(),retained=d[den].sum(),
                      pool=d.MN.sum()/d[den].sum(),mouse_mean=d[x].mean(),mouse_sd=d[x].std(),
                      mouse_min=d[x].min(),mouse_max=d[x].max()))
        t=out.query('group=="52_ASO"')
        for arm in ['52_M','52_W','26_M','26_W']:
            y=out[out.group==arm]
            tests.append(dict(reference=den,contrast='52_ASO_minus_'+arm,
                         ratio_mouse_means=t[x].mean()/y[x].mean(),
                         ratio_pooled=(t.MN.sum()/t[den].sum())/(y.MN.sum()/y[den].sum()),
                         n_assignments=math.comb(len(t)+len(y),len(t)),**diff(t[x],y[x])))
    write(a,'B03_motor_yield_groups',summaries)
    write(a,'B03_motor_yield_contrasts',tests)
if __name__=='__main__':main(args())
