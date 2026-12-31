"""Validate measurements and emit fixed-size transcript counts and per-library QC."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from source import save
from sra_blocks import check_runs,NUM,Q

Y=['Ddx3y','Eif2s3y','Uty','Kdm5d']
X=['Ddx3x','Eif2s3x','Kdm6a','Kdm5c']
KEEP=['Gapdh','Actb','Rplp0','B2m']
def read_tables(cache,scope):
    assert scope in ('focus','extra')
    run=check_runs()
    sel=[k for k,r in run.items() if (8714717<=int(r['gsm'][3:])<=8714725)==(scope=='focus')]
    assert len(sel)==(9 if scope=='focus' else 33)
    path=Path(cache)
    ref=pd.read_csv(path/'reference.csv')
    assert len(ref)==29 and ref.retained.min()>0 and ref.gene.is_unique
    data={k:[] for k in ['blocks','quality','ranges','evidence']}
    for key in sel:
        d=path/key
        assert (d/'complete').read_text().strip()=='3 blocks'
        for k in list(data):
            if k=='ranges' and not (d/(k+'.csv')).exists():continue
            t=pd.read_csv(d/(k+'.csv'))
            assert t.run.eq(key).all()
            if k!='ranges':
                assert t.gsm.eq(run[key]['gsm']).all()
            data[k].append(t)
    data={k:pd.concat(d,ignore_index=True) for k,d in data.items() if len(d)>0}
    b=data['blocks'];q=data['quality'];e=data['evidence']
    assert q.quality_pairs.eq(Q).all() and q.run.is_unique
    assert b.pairs.eq(NUM).all() and b.concatenated_read_sha256.is_unique
    assert (b.row_end-b.row_start+1).eq(NUM).all() and len(b)==len(sel)*3
    assert all(list(t.block)==[1,2,3] and list(t.row_start)==[1,int(run[k]['paired_fragments'])//2+1,int(run[k]['paired_fragments'])-NUM+1] for k,t in b.groupby('run'))
    assert e.groupby(['run','block']).size().eq(len(ref)).all()
    assert not e.duplicated(['run','block','gene']).any()
    assert set(e.gene)==set(ref.gene)
    assert e.groupby(['run','block']).any_pair.sum().equals(b.set_index(['run','block']).one_target.sort_index())
    data['reference']=ref
    return data

def audit(data,scope):
    b=data['blocks'];e=data['evidence'];runs=check_runs()
    per=[]
    for (key,n),t in e.groupby(['run','block'],sort=False):
        u=t.set_index('gene')
        d=dict(run=key,gsm=runs[key]['gsm'],group=runs[key]['group'],age=runs[key]['age'],block=n,
               xist_any=u.loc['Xist','any_pair'],xist_strong=u.loc['Xist','strong_pair'],xist_both=u.loc['Xist','both_mates'],
               y_any=u.loc[Y].any_pair.sum(),y_strong=u.loc[Y].strong_pair.sum(),y_both=u.loc[Y].both_mates.sum(),
               y_genes=u.loc[Y].strong_pair.gt(0).sum(),x_homologs_strong=u.loc[X].strong_pair.sum(),
               reference_strong=u.loc[KEEP].strong_pair.sum())
        assert d['x_homologs_strong'] and d['reference_strong']
        per.append(d)
    table=pd.DataFrame(per)
    seq=[]
    for run,v in table.groupby('run',sort=False):
        a=b[b.run==run];t=e[e.run==run];r=runs[run]
        pairs=a.pairs.sum()
        row=dict(series=r['series'],gsm=r['gsm'],run=run,condition=r['group'],age=r['age'],pairs=pairs,
                 sample_fraction=pairs/int(r['paired_fragments']),min_distinct=(a.distinct_pairs/a.pairs).min(),
                 n_fraction=a.ambiguous_bases.sum()/pairs/202,gc=a.gc_fraction.mean(),
                 ambiguous_pair=t.any_pair.sum()-t.strong_pair.sum(),
                 rejected_multi_target=a.multiple_target_genes.sum(),forward=t.forward.sum(),reverse=t.reverse.sum(),mixed=t.mixed.sum())
        for c in ['xist_any','xist_strong','xist_both','y_any','y_strong','y_both','x_homologs_strong','reference_strong']:
            row[c]=v[c].sum()
        row['min_y_genes']=v.y_genes.min()
        row['xist_positive_blocks']=(v.xist_strong>0).sum()
        row['y_positive_blocks']=(v.y_strong>0).sum()
        seq.append(row)
    d=pd.DataFrame(seq)
    d.rename(columns={'ambiguous_pair':'single_rule_only'},inplace=True)
    assert not d.duplicated('gsm').any()
    return dict(signals=table,summary=d)

def run(cache,out,scope='focus',replicate=None):
    z=read_tables(cache,scope)
    z.update(audit(z,scope))
    if replicate:
        other=read_tables(replicate,scope)
        other.update(audit(other,scope))
        equivalence=[]
        for k,t in z.items():
            if k=='ranges':continue
            pd.testing.assert_frame_equal(t,other[k],check_exact=True)
            equivalence.append(dict(scope=scope,table=k,rows=len(t),fields=len(t.columns),exact=True))
        save(out,'read_'+scope+'_equivalence',equivalence)
    for k,t in z.items():
        if k=='reference':
            save(out,'read_reference',t)
        else:save(out,'read_'+scope+'_'+k,t)

if __name__=='__main__':
    run(*sys.argv[1:])
