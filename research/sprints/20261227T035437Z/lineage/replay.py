"""String-based check of local mouse RNA counts, independent of the rolling code.
Usage: python replay.py INPUT WORK SRR... [SRR...]  OR python replay.py INPUT WORK
Read the panel and count files produced by tally.cpp. No sequences are exported.
"""
import csv
import sys
from pathlib import Path
import gzip
import zlib

W={'SRR17582220','SRR17582219','SRR17582218','SRR17582229'}
COMP=bytes.maketrans(b'ACGT',b'TGCA')
DNA=b'ACGT'


def table(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter='\t'))


def records(path):
    # Decompress up to the truncation point and keep only complete lines.
    with path.open('rb') as f:
        d=zlib.decompressobj(31)
        buf=b''
        while packet:=f.read(262144):
            while packet:
                if d.eof:d=zlib.decompressobj(31)
                data=d.decompress(packet)
                packet=d.unused_data
                parts=(buf+data).split(b'\n')
                buf=parts.pop()
                yield from parts


def probes(folder,work):
    desc=table(work/'panel.tsv')
    tx={m['transcript'].encode():bytearray() for m in desc}
    with gzip.open(folder/'Mus_musculus.GRCm38.cdna.all.fa.gz','rb') as f:
        for line in f:
            if line.startswith(b'>'):label=line[1:].split(None,1)[0]
            elif label in tx:tx[label].extend(line.strip())
    lookup={}
    for i,m in enumerate(desc):
        p=int(m['center0'])
        ref=bytes(tx[m['transcript'].encode()][p-15:p+16])
        assert len(ref)==31
        if int(m['reverse']):ref=ref.translate(COMP)[::-1]
        assert ref[15]==DNA[int(m['ref'])]
        for rev,word in enumerate((ref,ref.translate(COMP)[::-1])):
            key=(word[:15],word[16:])
            assert key not in lookup
            lookup[key]=(i,rev)
    return lookup,desc


def replay(folder,work,acc,probe,desc):
    counter=[[[0,set(),0,0] for _ in range(4)] for _ in desc]
    rows=records(folder/(acc+'.partial.gz'))
    left={pair[0] for pair in probe}
    n=0
    for _,seq,_,qual in zip(*([rows]*4)):
        n+=1
        assert len(seq)==len(qual)
        for a in range(len(seq)-30):
            prefix=seq[a:a+15]
            if prefix not in left:continue
            m=probe.get((prefix,seq[a+16:a+31]))
            if m is None:continue
            j,rev=m
            c=a+15
            if qual[c]<63 or min(qual[a:a+31])<53:continue
            allele=seq[c:c+1]
            base=DNA.find(allele.translate(COMP) if rev else allele)
            if base<0:continue
            cell=counter[j][base]
            cell[0]+=1
            cell[1].add(c)
            cell[2]+=20<=c<len(seq)-20
            cell[3]+=int(not rev)
        if acc in W and n==1_000_000:break
    t=table(work/(acc+'.tsv'))
    expected={(j,b) for j,m in enumerate(desc) for b in range(4) if int(m['altmask'])&(1<<b)}
    assert {(int(r['index']),int(r['alt'])) for r in t}==expected and len(t)==len(expected)
    for r in t:
        j,b=int(r['index']),int(r['alt'])
        z=counter[j]
        ref=z[int(desc[j]['ref'])][0]
        alt,offsets,inner,fwd=z[b]
        total=sum(v[0] for v in z)
        y=(j,b,n,ref,total-ref-alt,alt,int(len(offsets)>1),inner,sum(v[2] for v in z),fwd)
        assert tuple(map(int,r.values()))==y,(acc,r,y)
    print(acc,n,len(t),'verified',flush=True)


if __name__=='__main__':
    if not __debug__:raise ValueError('Keep assertions on')
    folder,work=map(Path,sys.argv[1:3])
    runs=sys.argv[3:] or [r['run_or_reference'] for r in table(folder/'inputs.tsv') if r['group']!='reference']
    p,desc=probes(folder,work)
    for acc in runs:replay(folder,work,acc,p,desc)
