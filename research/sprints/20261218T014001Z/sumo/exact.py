"""H10e. Exact gene attribution within two Ensembl transcript collections only."""
from check import *
import ahocorasick
from collections import defaultdict
GENES='Gapdh Cox7c Rps29 Tpt1 Pgk1 Rpl12 Rpl9 Rpl10 Eno1 Rpl27 Rpl28 Rps23 Rps28 Rpl11 Rpl5 Uba52 Rpl37a Rpl19 Cycs Atp2a1 Acta1 Ckm Tpm1 Tnnt3 Ar Eda2r Ndufa5'.split()
def records(path):
    with gzip.open(path,'rt')as f:
        h=None
        for l in f:
            if l.startswith('>'):
                if h:yield h,s
                h=l[1:].strip();s=''
            else:s+=l.strip()
        if h:yield h,s
def key(h):
    return re.search(r' gene:(\S+)',h)[1]
def sym(h):
    z=re.search(r' gene_symbol:(\S+)',h)
    return z[1]if z else None
def rc(s):return s.translate(str.maketrans('ACGT','TGCA'))[::-1]
def run(root,out):
    meta=getmeta(root)
    chosen={}
    for title,run in meta.items():
        with gzip.open(root/'csmall'/(run+'.1'),'rt')as f:
            for _ in range(N):
                h,s,p,q=[f.readline().strip()for i in range(4)]
                if len(s)==101 and 'N' not in s:
                    chosen.setdefault(s,Counter())[title]+=1
    # Candidate look-up in coding references, followed by a scan of both databases
    # to drop any word assigned to multiple gene identifiers.
    selected=[];kmap={}
    for h,s in records(root/MM):
        if sym(h)in GENES:
            selected.append(s)
            kmap[key(h)]=sym(h)
    a=ahocorasick.Automaton(ahocorasick.STORE_INTS)
    for s in selected:
        for strand in [s,rc(s)]:
            for j in range(len(strand)-50):a.add_word(strand[j:j+51],1)
    a.make_automaton()
    hit={s:v for s,v in chosen.items()if next(a.iter(s),None)}
    del chosen,a
    rows=[]
    for k in [51,101]:
        # Require an exact match to the central 51 bases or to all 101.
        pos=(101-k)//2
        small=defaultdict(Counter)
        for s,v in hit.items():small[s[pos:pos+k]].update(v)
        u=ahocorasick.Automaton()
        for s in small:
            for strand in [s,rc(s)]:
                val=u.get(strand,[])
                u.add_word(strand,val+[s])
        u.make_automaton()
        gen=defaultdict(set)
        for path in [root/MM,root/'mmnon.fasta.gz']:
            for h,s in records(path):
                for end,ss in u.iter(s):
                    for w in ss:gen[w].add(key(h))
        z=Counter()
        for s,counts in small.items():
            if len(gen[s])!=1:continue
            ident=next(iter(gen[s]))
            if ident in kmap:
                for name,n in counts.items():z[kmap[ident],name]+=n
        for g in GENES:
            for group in ['WT','MUT','KRKR','ASO']:
                numbers=[n for n in meta if n.startswith(group+'_')]
                assert len(numbers)==3
                v=[z[g,n]for n in numbers]
                rows.append(dict(gene=g,k=k,arm=group,total=sum(v),minimum=min(v),maximum=max(v)))
    df=pd.DataFrame(rows)
    df.to_csv(out/'exact.csv',index=False)
    print(df.pivot(index='gene',columns=['k','arm'],values='total').to_string())
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
