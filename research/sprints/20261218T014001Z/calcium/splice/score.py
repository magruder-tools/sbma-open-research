"""P65d. Aggregate exact matches in GSE305395 public mouse RNA-seq.
Compare mouse libraries with equal weights. No input sequences in results.
"""
from prefix import *
import numpy as np
import pandas as pd
from itertools import combinations,product


def words(d,k):
    p=paths(d)
    def bridge(name,s):
        u,v,w=p[name]
        return {'J':u[-k:]+v[:k],'K':v[-k:]+w[:k],'S':u[-k:]+w[:k],'B':u[-k:]+v+w[:k]}[s]
    bank={
        'J23':bridge('Atp2a1','J'),
        'J21':bridge('Atp2a1','K'),
        'S':bridge('Atp2a1','S'),
        'distal':bridge('Atp2a2','J'),
        'prox':bridge('Atp2a2prox','J'),
        'common':bridge('Atp2a2','K'),
        'U':bridge('Uchl1','B'),
        'Ualt':bridge('Uchl1alternate','B'),
        'Udel':bridge('Uchl1','S'),
        'C0':bridge('Clcn1','K'),
        'C1':bridge('Clcn1alt','J'),
        'C2':bridge('Clcn1alt','K')}
    x=piece(d,'p65pln')
    # Same number of central sites in a coding and a downstream window.
    for key,start in [('coding',53343943),('down',53344199)]:
        for i in range(-48,49):
            bank[key+str(i)]=x(start+i-k+1,start+i+k)
    return bank


def automaton(d,widths):
    a=ahocorasick.Automaton()
    entries={}
    for k in widths:
        for name,s in words(d,k).items():
            key='coding' if name.startswith('coding') else 'down' if name.startswith('down') else name
            for strand in [s,reverse(s)]:
                if strand in entries:assert entries[strand]==(k,key,len(s))
                entries[strand]=(k,key,len(s))
    for s,t in entries.items():a.add_word(s,t)
    a.make_automaton()
    return a


def sample(run,p,a,skip=0,extent=N):
    cnt=Counter()
    seen=set()
    with gzip.open(p/(run+'.matches.jsonl.gz'),'rt') as h:
        for line in h:
            j,s,t,q,w=json.loads(line)
            if not skip<j<=skip+extent:continue
            matches={}
            for i,(bases,phred) in enumerate([(s,q),(t,w)]):
                for end,(k,key,n) in a.iter(bases):
                    Q=ord(min(phred[end-n+1:end+1]))-33
                    matches.setdefault((k,0),set()).add(key)
                    if Q>=20:matches.setdefault((k,20),set()).add(key)
            if not matches:continue
            seq=s+t
            new=seq not in seen
            seen.add(seq)
            for (k,Q),z in matches.items():
                overlap=z.intersection(['J21','J23'])
                x=z.copy()
                if overlap and 'S' in z:
                    x.add('conflict')
                    x.difference_update(['J21','J23','S'])
                elif overlap:
                    x.add('union')
                    if len(overlap)==2:x.add('both')
                for part in ['whole','early' if j<=skip+extent//2 else 'late']+(['unique'] if new else []):
                    cnt.update((k,Q,part,name) for name in x)
    return cnt


def values(v):
    def share(num,den):
        return (100*num/(den+num)) if den+num else np.nan
    y=v['S'];j=v['J23'];k=v['J21']
    return {'mean':share(y,(j+k)/2),'onlyJ23':share(y,j),'onlyJ21':share(y,k),
            'either':share(y,v['union']),'proxy2b':share(v['prox'],v['distal'])}


def compare(u,v):
    delta=u.mean()-v.mean()
    a=(u.sum()-u)/(len(u)-1)
    b=(v.sum()-v)/(len(v)-1)
    omit=np.r_[a-v.mean(),u.mean()-b]
    both=(a[:,None]-b).ravel()
    z=np.r_[u,v]
    alts=[]
    for sel in combinations(range(len(z)),len(u)):
        i=list(sel)
        alts.append(z[i].mean()-np.delete(z,i).mean())
    return [delta,omit.min(),omit.max(),both.min(),both.max(),
            int((u[:,None]>v).sum()),int((u[:,None]==v).sum()),
            int(sum(abs(t)>=abs(delta)-1e-12 for t in alts)),len(alts)]


def report(d,p,out):
    widths=[12,16,20,24]
    a=automaton(d,widths)
    digests=json.loads((HERE/'prefixes.json').read_text())
    runs=study(d,False)
    data={};tech=[]
    for arm,i,r in runs:
        run=r['run_accession']
        hashes,stats,hits,n=json.loads((p/(run+'.info.json')).read_text())
        assert n==N and hashes==digests[run]
        tech.append([arm,hits,stats[1]['good1'],stats[1]['good2']])
        data[(arm,i)]=sample(run,p,a)
    raw='S J23 J21 union both conflict distal prox common U Ualt Udel C0 C1 C2 coding down'.split()
    gr=[];cm=[];tot=[]
    for k,Q,part in product(widths,[0,20],['whole','early','late','unique']):
        x=[k,Q,part]
        armdata={}
        for arm in ['WT','AR113Q','ASO']:
            counts=[{name:data[(arm,str(i))][k,Q,part,name] for name in raw} for i in range(1,5)]
            table=pd.DataFrame([{**c,**values(c)} for c in counts])
            armdata[arm]=table
            pooled=table[raw].sum().to_dict()
            tot.append([*x,arm,*[pooled[key] for key in raw]])
            for name,y in table.items():
                gr.append([*x,arm,name,y.count(),y.mean(),y.median(),y.min(),y.max(),values(pooled).get(name,y.sum())])
        for u,v in [('AR113Q','WT'),('ASO','AR113Q'),('ASO','WT')]:
            for name in table:
                l=armdata[u][name].values;r=armdata[v][name].values
                if np.isfinite(np.r_[l,r]).all():
                    cm.append([*x,u,v,name,*compare(l,r)])
    fields='flank minQ subset '
    out.mkdir(exist_ok=True,parents=True)
    for fn,rows,names in [('total',tot,'group '+' '.join(raw)),
                          ('group',gr,'group measure defined mean median min max aggregate'),
                          ('diff',cm,'test reference measure delta omitMin omitMax bothMin bothMax positive equal permTail possible')]:
        pd.DataFrame(rows,columns=(fields+names).split()).to_csv(out/(fn+'.csv'),index=False,float_format='%.10g')
    df=pd.DataFrame(tech,columns='arm prefilter good1 good2'.split())
    df.groupby('arm').agg(['min','mean','max']).to_csv(out/'quality.csv')


if __name__=='__main__':
    report(*map(Path,sys.argv[1:4]))
