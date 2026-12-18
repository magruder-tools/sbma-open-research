"""P65d,g. Check short words against Ensembl 102, and re-count without an automaton."""
from score import *
sys.path.insert(0,str(HERE.parents[1]/'ligand'/'segments'))
from molecules import REF,REFSITE,REFSHA,cached
from collections import defaultdict


def validate(d,out,fetch):
    p=cached(d/REF,REFSITE+REF,REFSHA,fetch)
    ks=[12,16,20,24]
    names='J23 J21 S distal prox common U Ualt Udel C0 C1 C2'.split()
    a=ahocorasick.Automaton()
    for k in ks:
        w=words(d,k)
        for name in names:
            for f in [w[name],reverse(w[name])]:
                assert f not in a
                a.add_word(f,(k,name))
    a.make_automaton()
    hits=defaultdict(list)
    def scan(t,g,s):
        for key in set(x for j,x in a.iter(s)):
            hits[key].append((t,g,len(s)))
    t=None;seen=set()
    with gzip.open(p,'rt') as f:
        for line in f:
            if line.startswith('>'):
                if t:scan(t,g,s)
                t=line[1:].split()[0]
                z=re.search(r' gene_symbol:([^ ]+) ',line)
                g=z[1] if z else '_'
                assert t not in seen
                seen.add(t)
                s=''
            else:s+=line.strip().upper()
    if t:scan(t,g,s)
    out.mkdir(parents=True,exist_ok=True)
    rows=[]
    for k in ks:
        for name in names:
            h=hits[(k,name)]
            if name=='S':assert h==[('ENSMUST00000146973.1','Atp2a1',681)]
            if name in ('J21','J23'):assert h==[('ENSMUST00000032974.12','Atp2a1',3477)]
            for q in h or [('-','-',0)]:
                rows.append([len(seen),k,name,len(h),*q])
    pd.DataFrame(rows,columns='searched k site matched transcript symbol length'.split()).to_csv(out/'lookup.csv',index=False)


def literal(d,cache,out):
    w=words(d,16)
    # In the transcript orientation, derive the three junctions from the two
    # Ensembl sequences using exon-end distances from the end of each RNA.
    src={}
    with gzip.open(d/REF,'rt') as f:
        t=None
        for r in f:
            if r.startswith('>'):
                t=r.split()[0][1:] if ' gene_symbol:Atp2a1 ' in r else None
                if t:src[t]=''
            elif t:src[t]+=r.strip().upper()
    a=src['ENSMUST00000032974.12']
    b=src['ENSMUST00000146973.1']
    # Genomic terminal exon begins two bases earlier on the low-coordinate end of a.
    q=[a[-269-16:-269+16],a[-269-42-16:-269-42+16],b[-267-16:-267+16]]
    assert q==[reverse(w[k]) for k in ['J23','J21','S']]
    rows=[]
    for arm,i,r in study(d,False):
        run=r['run_accession']
        counts=Counter()
        with gzip.open(cache/(run+'.matches.jsonl.gz'),'rt') as f:
            for line in f:
                j,s,t,_,_=json.loads(line)
                z=[int(x in s or x in t or reverse(x) in s or reverse(x) in t) for x in q]
                if not any(z):continue
                assert not z[2] or not any(z[:2])
                for k,n in enumerate(z):counts[k]+=n
                if z[2]:
                    # An exact 32-mer is weak evidence for a complete form.
                    # Require a longer match around this junction when available.
                    for h in [20,24,32,40,50,60]:
                        y=b[-267-h:-267+h]
                        counts[h]+=int(y in s or y in t or reverse(y) in s or reverse(y) in t)
                    counts[3]+=int(q[2] in s or reverse(q[2]) in s)
                    counts[4]+=int(q[2] in t or reverse(q[2]) in t)
                    counts[5]+=int((q[2] in s or reverse(q[2]) in s) and (q[2] in t or reverse(q[2]) in t))
        rows.append([arm,*[counts[k] for k in [0,1,2,3,4,5,20,24,32,40,50,60]],200*counts[2]/(2*counts[2]+counts[0]+counts[1])])
    tab=pd.DataFrame(rows,columns='arm J23 J21 S mate1 mate2 bothMates k20 k24 k32 k40 k50 k60 percent'.split())
    g=tab.groupby('arm')
    h=g.sum().drop(columns='percent')
    h['mean']=g.percent.mean()
    h.to_csv(out/'literal.csv')
    prev=pd.read_csv(out/'group.csv')
    for arm in h.index:
        v=prev[(prev.flank==16)&(prev.minQ==0)&(prev.subset=='whole')&(prev.group==arm)].set_index('measure')
        for k in ['J23','J21','S']:assert v.loc[k,'aggregate']==h.loc[arm,k]
        assert np.isclose(v.loc['mean','mean'],h.loc[arm,'mean'],rtol=1e-9)


if __name__=='__main__':
    d,c,out=map(Path,sys.argv[1:4])
    validate(d,out,'--fetch' in sys.argv)
    literal(d,c,out)
