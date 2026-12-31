"""Consistency checks across both GEO series, including total orientation by marker."""
from pathlib import Path
import pandas as pd
from source import save
import sys

def joined(folder,kind):
    a,b=[pd.read_csv(Path(folder)/f'read_{scope}_{kind}.csv') for scope in ('focus','extra')]
    assert set(a.run).isdisjoint(set(b.run))
    return pd.concat([a,b],ignore_index=True)

def run(out):
    d=joined(out,'summary')
    assert d.run.is_unique and d.gsm.is_unique and len(d)==42
    b=joined(out,'blocks')
    assert b.concatenated_read_sha256.nunique()==len(b)==126
    q=joined(out,'quality')
    e=joined(out,'evidence')
    assert all(set(x.run)==set(d.run) for x in [b,q,e])
    assert d.pairs.sum()==b.pairs.sum()==12600000
    assert e.any_pair.sum()==b.one_target.sum()==(d.forward+d.reverse+d.mixed).sum()
    assert (e.any_pair>=e.strong_pair).all()
    assert (e.any_pair==e.forward+e.reverse+e.mixed).all()
    cols=['any_pair','strong_pair','both_mates','forward','reverse','mixed','supports_coding_tx','supports_other_tx']
    data=[]
    for key in ['all']+list(d.series.unique()):
        t=d if key=='all' else d[d.series==key]
        h=e[e.run.isin(t.run)]
        for g,v in [('all',h)]+list(h.groupby('gene',sort=True)):
            k=v[cols].sum().to_dict()
            data.append(dict(series=key,gene=g,animals=t.gsm.nunique(),pairs=t.pairs.sum(),**k,
                fraction_forward=k['forward']/k['any_pair'] if k['any_pair'] else None,
                samples_forward=v.loc[v.forward>0,'gsm'].nunique(),
                samples_reverse=v.loc[v.reverse>0,'gsm'].nunique()))
    save(out,'read_union_markers',data)
    z=d.merge(q,on=['run','gsm'],validate='one_to_one')
    group=[]
    for name,ss in [('GSM8714723',z.gsm=='GSM8714723'),('other_41',z.gsm!='GSM8714723'),('all',z.gsm!='')]:
        a=z[ss]
        for k in ['xist_strong','xist_any','xist_both','y_strong','y_any','y_both','y_positive_blocks',
              'x_homologs_strong','reference_strong','sample_fraction','min_distinct','gc','n_fraction','r1_q30','r2_q30']:
            group.append(dict(group=name,marker=k,n=len(a),minimum=a[k].min(),median=a[k].median(),maximum=a[k].max()))
    save(out,'read_union_qc',group)

if __name__=='__main__':run(*sys.argv[1:])
