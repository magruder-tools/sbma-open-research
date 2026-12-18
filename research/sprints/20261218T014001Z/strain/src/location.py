"""X12i. Compare proximity of exact mouse read matches against actual eligible instrument positions."""
from pathlib import Path
import numpy as np,pandas as pd,sys,os
from collections import Counter,defaultdict
def coords(v):
    return ((v>>48).astype('int32'),((v>>24)&0xffffff).astype('int32'),(v&0xffffff).astype('int32'))
def load(work,tracks):
    from extension import read,six
    os.chdir(work)
    base=pd.concat([read('w_full.tsv'),read('dt_full.tsv')])
    table=base.drop_duplicates('id').set_index('id')[['gene','chr']]
    frame=[];by={}
    for run,g in base.groupby('run'):
        u=pd.read_csv(tracks/(run+'.digest'),sep='\t',names=['run','read','tile','id','allele','digest'])
        p=np.load(tracks/(run+'.npy'),allow_pickle=False)
        t,x,y=coords(p)
        u['x']=x[u.read.to_numpy()]
        u['y']=y[u.read.to_numpy()]
        u['group']=g.group.iloc[0]
        frame.append(u)
        for tile in np.unique(t):
            ix=t==tile
            by[run,int(tile)]=(x[ix],y[ix])
    q=pd.concat(frame,ignore_index=True).join(table,on='id')
    return q[~q.chr.isin(six)],by
def tail(p,k):
    pmf=np.array([1.])
    for h in p:pmf=np.convolve(pmf,[1-h,h])
    return pmf[k:].sum()
def probabilities(q,to,src,a,by,restrict=None):
    u=q[q.allele==a]
    if restrict is not None:u=u[u.id.isin(restrict)]
    u=u.sort_values('id').drop_duplicates(['run','read'])
    tgt=u[u.group.eq(to)]
    other=u[u.group.isin(src)]
    records=[]
    for z in tgt.itertuples():
        r=other[(other.digest==z.digest)&(other.id==z.id)]
        if r.empty:continue
        points=[]
        counts=Counter()
        for tile,v in r.groupby('tile'):
            if (z.run,tile) not in by:continue
            x,y=by[z.run,tile]
            dist=np.repeat(np.int32(100000),len(x))
            for h in v.itertuples():
                dist=np.minimum(dist,np.maximum(abs(x-h.x),abs(y-h.y)))
                if tile==z.tile:points.append(max(abs(z.x-h.x),abs(z.y-h.y)))
            counts['tile']+=len(x)
            for d in [100,2500]:
                n=np.count_nonzero(dist<=d)
                counts[d]+=n
                if tile==z.tile:counts['same',d]=n/len(x)
        rec=dict(gene=z.gene,id=z.id,run=z.run,read=z.read,dmin=min(points,default=1e6),
                 same=bool(points),p_tile=counts['tile']/750000)
        for d in [100,2500]:
            rec['p'+str(d)]=counts[d]/750000
            rec['same'+str(d)]=counts['same',d]
        records.append(rec)
    return pd.DataFrame(records)
def analyze(q,by,out):
    from extension import root,read,counts,write
    assert out!=root and root not in out.parents
    w=counts(read('w_full.tsv'))
    high=pd.read_csv(root/'results'/'x12_high_genes.csv')
    genes=pd.read_csv(root/'results'/'x12_genes.csv')
    rows=[];changed=[]
    for to,src,k in [('W',['D','T'],0),('W',['D'],0),('W',['T'],0),('D',['W'],1),('T',['W'],1)]:
        u=q[q.allele==k]
        if k==0:select=set(u[u.gene.isin(genes.loc[genes.strength.ge(10),'gene'])].id)
        else:select=set(w[(w.f>=.9)&w.gene.isin(high.loc[high.label.eq(to),'gene'])].index)
        for key,restrict in [('all',None),('limb10' if k==0 else 'Whigh_W90',select)]:
            t=probabilities(q,to,src,k,by,restrict)
            meta=dict(to=to,sources='+'.join(src),panel=key)
            for rule in ['tile',100,2500]:
                seen=t.same if rule=='tile' else (t.dmin<=rule)
                for condition in (['all'] if rule=='tile' else ['all','same_tile']):
                    p=t['p_tile'] if rule=='tile' else t[('p' if condition=='all' else 'same')+str(rule)]
                    rows.append(dict(**meta,matches=len(t),distance=rule,conditional=condition,
                       observed=seen.sum(),genes=t[seen].gene.nunique(),runs=t[seen].run.nunique(),
                       expectation=p.sum(),tail=tail(p,int(seen.sum()))))
            if key!='all' and (to!='W' or len(src)>1):
                a=u[u.group.eq(to)&u.id.isin(select)]
                markers=set(zip(t.loc[t.dmin<=2500,'run'],t.loc[t.dmin<=2500,'read']))
                keep=a[[pair not in markers for pair in zip(a.run,a.read)]]
                changed.append(dict(**meta,original_votes=len(a),remaining_votes=len(keep),
                     genes=keep.gene.nunique(),run_count=keep.run.nunique(),reads=keep.drop_duplicates(['run','read']).shape[0]))
    write(rows,out/'x12_proximity.csv')
    write(changed,out/'x12_far.csv')
if __name__=='__main__':
    w,d,out=(Path(f).resolve() for f in sys.argv[1:])
    analyze(*load(w,d),out)
