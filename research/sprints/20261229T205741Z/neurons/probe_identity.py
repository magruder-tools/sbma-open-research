"""Exact reference matches for an archived Affymetrix array probe table.
Reads only two checked vectors from the fixed, hash-verified XDR2 data object.
Does not evaluate R expressions, redistribute oligos or infer hybridization.
"""
from common import *
from probes import transcriptome
from collections import defaultdict
import struct,bisect

GENES='Uts2 Uts2b Uts2r Calca Calcb Vip Ucn Vgf Gabra2 Chat Mnx1'.split()
def annotation(f):
    with gzip.open(f['GPL1261.annot.gz'],'rt') as a:
        for s in a:
            if s.startswith('!platform_table_begin'):break
        x=pd.read_csv(a,sep='\t',dtype=str,comment='!',quoting=csv.QUOTE_NONE,keep_default_na=False)
        assert x.iloc[:,0].is_unique
        return dict(zip(x.iloc[:,0],x.iloc[:,2]))

def read(data_path,targets):
    with tarfile.open(data_path) as t:
        with gzip.open(t.extractfile('mouse4302probe/data/mouse4302probe.rda')) as f:
            buf=f.read()
    assert buf.startswith(b'RDX2\nX\n') and len(buf)==33470898
    assert b'Probe.Set.Name' in buf[-256:] and b'sequence' in buf[-256:]
    count=496468
    def strings(offset):
        tag,n=struct.unpack_from('>II',buf,offset)
        assert (tag,n)==(784,count)
        j=offset+8
        for _ in range(n):
            tag,nbytes=struct.unpack_from('>II',buf,j)
            assert tag==262153 and 0<nbytes<120
            yield buf[j+8:j+8+nbytes]
            j+=8+nbytes
    oligos=defaultdict(list)
    for x,name in zip(strings(57),strings(20355314),strict=True):
        if name.decode() in targets:
            assert len(x)==25 and re.fullmatch(b'[ACTG]+',x)
            oligos[name.decode()].append(x)
    return oligos
def run(folder,out):
    f=files(folder,['GPL1261','aux','mouse102'])
    names=annotation(f)
    selected={k:v for k,v in names.items() if v in GENES}
    p=read(f['mouse4302probe_2.18.0.tar.gz'],selected)
    print(len(p),len(selected),flush=True)
    seq,index,keys=transcriptome(f['Mus_musculus.GRCm38.cdna.all.fa.gz'])
    summary=[];matches=[]
    for k,v in sorted(selected.items()):
        agg=defaultdict(set)
        for i,w in enumerate(p[k]):
            for strand,pattern in [('+',w),('-',w.translate(bytes.maketrans(b'ACGT',b'TGCA'))[::-1])]:
                j=-1
                while (j:=seq.find(pattern,j+1))>=0:
                    g,s,t=keys[bisect.bisect_right(index,j)-1]
                    agg[g,s,strand].add(i)
        target=set();other=set()
        for (g,s,d),a in sorted(agg.items()):
            matches.append(dict(probe=k,label=v,match_id=g,matched_gene=s,strand=d,n=len(a)))
            (target if s==v else other).update(a)
        summary.append(dict(probe=k,label=v,total=len(p[k]),target=len(target),
                   target_only=len(target-other),other=len(other),unmatched=len(p[k])-len(target|other)))
        print(k,v,len(p[k]),len(target-other),flush=True)
    write(out,'probe_identity',summary);write(out,'probe_matches',matches)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable checks')
    run(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else HERE/'results')
