"""P63n. Independent, bytes-based Uchl1 count. Run after reads.py in same output directory."""
from pathlib import Path
import gzip,sys,re,csv
from collections import defaultdict

def makebank(p):
    x=defaultdict(set)
    with gzip.open(p,'rb') as f:
        keep=False
        seq=b''
        def record(s):
            assert not set(s)-set(b'ACGT')
            r=s[::-1].translate(bytes.maketrans(b'ACGT',b'TGCA'))
            for k in (31,41):
                x[k].update(t[i:i+k] for t in (s,r) for i in range(len(t)-k+1))
        for row in f:
            if row[:1]==b'>':
                if keep:record(seq)
                keep=b' gene_symbol:Uchl1 ' in row
                seq=b''
            elif keep:
                seq+=row.strip().upper()
        if keep:record(seq)
    return x


def replay(d,out):
    # Independent ordering by numeric run ID. Compare with the ENA-to-GEO join.
    a=makebank(d/'Mus_musculus.GRCm38.cdna.all.fa.gz')
    b=makebank(d/'Mus_musculus_balbcj.BALB_cJ_v1.cdna.all.fa.gz')
    bank={k:a[k]&b[k] for k in a}
    for k in bank:
        tab=list(csv.DictReader(open(out/f'eligible{k}.csv')))
        u=next(r for r in tab if r['gene']=='Uchl1')
        assert int(u['shared'])==int(u['retained'])==len(bank[k])
    allrows=list(csv.DictReader(open(out/'readcounts.csv')))
    tally=defaultdict(int)
    for i in range(12):
        run='SRR'+str(27598302-i)
        side=['L','R'][i//3%2]
        strain=['C','B'][i//6]
        counts=defaultdict(int)
        hits=defaultdict(set)
        with gzip.open(d/(run+'.prefix.gz'),'rb') as f:
            for j in range(400000):
                h=f.readline()
                assert h.split()[0]==b'@'+run.encode()+b'.'+str(j+1).encode()
                s=f.readline().rstrip()
                sep=f.readline()
                q=f.readline().rstrip()
                assert sep[0]==43 and len(s)==len(q)==50
                # Every 41-match implies at least one 31-match.
                loc=[i for i in range(20) if s[i:i+31] in bank[31]]
                if not loc:continue
                for k in (31,41):
                    l=loc if k==31 else [i for i in loc if i<10 and s[i:i+41] in bank[41]]
                    if not l:continue
                    counts[k,'all']+=1
                    if any(all(x-33>=20 for x in q[t:t+k]) for t in l):
                        counts[k,'q20']+=1
                        counts[k,'early' if j<200000 else 'late']+=1
                        hits[k].add(s)
        for k in bank:counts[k,'distinct']=len(hits[k])
        for (k,t),n in counts.items():tally[k,t,side,strain]+=n
        print(run,'ok',flush=True)
    n=0
    for r in allrows:
        if r['gene']=='Uchl1':
            for strain in 'CB':
                assert int(r[strain])==tally[int(r['k']),r['rule'],r['side'],strain]
                n+=1
    assert n==40
    print(n,'arm totals agree')


if __name__=='__main__':replay(*map(Path,sys.argv[1:3]))
