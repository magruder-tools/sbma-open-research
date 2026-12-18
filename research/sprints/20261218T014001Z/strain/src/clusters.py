"""X12f. Verify all votes against the finished tables, then summarize duplication in the read blocks."""
from pathlib import Path
import os,sys
import numpy as np,pandas as pd
from extension import root,read,write,setup,six,augment,mapping

def check(work,cache,tracks,out):
    assert root!=out and root not in out.parents
    os.chdir(work)
    info=setup(cache)
    w=read('w_full.tsv')
    base=pd.concat([w,read('dt_full.tsv')],ignore_index=True)
    v=augment(w,info,mapping())
    majority=set(v[v.f>=.9].index)
    allobs=[];packed=[];runs=[];tiles=[]
    for run,g in base.groupby('run'):
        lab=g.group.iloc[0]
        p=pd.read_csv(tracks/(run+'.digest'),sep='\t',names=['run','read','tile','id','allele','hash'])
        assert p.run.eq(run).all() and p.read.between(0,749999).all()
        raw=np.load(tracks/(run+'.npy'),allow_pickle=False)
        assert len(raw)==750000 and (p.tile.to_numpy()==(raw[p.read.to_numpy()]>>48)).all()
        packed.append(raw)
        totals=g.set_index('id')[['b2','a2','e2']].sort_index()
        totals=totals[totals.sum(axis=1)>0]
        exp=p.groupby(['id','allele']).size().unstack(fill_value=0).reindex(columns=[0,1,2],fill_value=0)
        pd.testing.assert_index_equal(totals.index,exp.index)
        np.testing.assert_array_equal(totals.values,exp.to_numpy())
        runs.append(dict(run=run,group=lab,clusters=len(raw),distinct=len(np.unique(raw)),votes=len(p),
                    reads_with_votes=p.read.nunique(),sequences_with_votes=p['hash'].nunique()))
        t,n=np.unique(raw>>48,return_counts=True)
        tiles.extend(dict(run=run,group=lab,tile=a,reads=b) for a,b in zip(t,n))
        p['group']=lab
        allobs.append(p)
    a=np.concatenate(packed)
    assert len(a)==9000000
    runs.append(dict(run='total',group='all',clusters=len(a),distinct=len(np.unique(a)),
                   votes=sum(r['votes'] for r in runs),reads_with_votes=sum(r['reads_with_votes'] for r in runs),
                   sequences_with_votes=pd.concat([p['hash'] for p in allobs]).nunique()))
    write(tiles,out/'x12_tiles.csv')
    write(runs,out/'x12_reads.csv')
    pos=base.drop_duplicates('id').set_index('id')[['chr','gene']]
    obs=pd.concat(allobs).join(pos,on='id').join(info,on='gene',validate='many_to_one')
    obs=obs[~obs.chr.isin(six)]
    seen={k:set(g['hash']) for k,g in obs.groupby('group')}
    rows=[]
    for group,d in obs.groupby('group'):
        other=set.union(*(s for k,s in seen.items() if k!=group))
        for basekey,b in d.groupby('allele'):
            for name,y in [('all',b),('W_high_supported',b[b.Whigh.eq(True)&b.id.isin(majority)]),
                           ('limb10',b[b.limb10.eq(True)]),('m05',b[b.m05.eq(True)])]:
                distinct=y.drop_duplicates(['run','read'])
                rows.append(dict(group=group,allele=['ref','AJ','third'][basekey],panel=name,votes=len(y),
                    genes=y.gene.nunique(),sites=y.id.nunique(),runs=y.run.nunique(),tiles=y.tile.nunique(),
                    reads=len(distinct),sequences=y['hash'].nunique(),reads_seen_outside_group=distinct['hash'].isin(other).sum(),
                    reads_seen_W=distinct['hash'].isin(seen['W']).sum() if group!='W' else None,
                    reads_seen_D=distinct['hash'].isin(seen['D']).sum() if group!='D' else None,
                    reads_seen_T=distinct['hash'].isin(seen['T']).sum() if group!='T' else None))
    write(rows,out/'x12_duplicates.csv')
if __name__=='__main__':check(*(Path(p).resolve() for p in sys.argv[1:]))
