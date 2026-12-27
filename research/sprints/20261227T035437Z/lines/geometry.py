"""Do assigned genes have indistinguishable annotated exon paths?
Structural audit, not an estimate of alignments or an assumption of uniform coverage.
Uses Ensembl release 113 GTF only. No raw reads, transcript sequences or donors.
"""
from pathlib import Path
from collections import defaultdict
import sys,hashlib,gzip,urllib.request,re
import numpy as np,pandas as pd
from source import publish

REF='Homo_sapiens.GRCh38.113.gtf.gz'
URL='https://ftp.ensembl.org/pub/release-113/gtf/homo_sapiens/'+REF
DIGEST='62f1709b40e083ce9d4cdc64a86b5ffec2c5d5371434bb7095c74dc89079c466'
REGIONS={'15':(41828092,41848155),'4':(158124474,158202877)}
NAMES={'ENSG00000243708':'PLA2G4B','ENSG00000168970':'JMJD7-PLA2G4B',
       'ENSG00000243789':'JMJD7','ENSG00000248429':'GASK1B-AS1','ENSG00000164125':'GASK1B'}
FOCUS=[('PLA2G4B','JMJD7-PLA2G4B'),('JMJD7','JMJD7-PLA2G4B'),('GASK1B-AS1','GASK1B')]
GENES={v:k for k,v in NAMES.items()}


def reference(folder):
    path=folder/REF
    if not path.exists():
        folder.mkdir(exist_ok=True,parents=True)
        with urllib.request.urlopen(URL,timeout=210) as r:b=r.read(100000000)
        assert hashlib.sha256(b).hexdigest()==DIGEST
        path.write_bytes(b)
    assert hashlib.sha256(path.read_bytes()).hexdigest()==DIGEST
    return path


def read(path):
    data=defaultdict(lambda:defaultdict(list))
    strand={}
    with gzip.open(path,'rb') as f:
        for raw in f:
            if not raw.startswith((b'15\t',b'4\t')) or b'\texon\t' not in raw:continue
            h=raw.decode().split('\t')
            if h[2]!='exon':continue
            start,end=int(h[3]),int(h[4])
            left,right=REGIONS[h[0]]
            if end<left or start>right:continue
            gene=re.search(r'gene_id "([^"]+)"',h[8])[1]
            if gene not in NAMES:continue
            assert re.search(r'gene_name "([^"]+)"',h[8])[1]==NAMES[gene]
            assert start>=left and end<=right
            if gene in strand:assert strand[gene]==h[6]
            strand[gene]=h[6]
            transcript=re.search(r'transcript_id "([^"]+)"',h[8])[1]
            data[gene][transcript].append((start,end))
    assert set(data)==set(NAMES)
    for gene in data:
        for tid,q in data[gene].items():
            q.sort()
            assert all(a[1]<b[0] for a,b in zip(q,q[1:]))
    return data,strand


def paths(exons,k):
    # Always in ascending genomic order. This ignores strand deliberately.
    total=sum(e-s+1 for s,e in exons)
    result=set()
    for i,(s,e) in enumerate(exons):
        for u in range(s,e+1):
            p=[]
            rem=k
            for j in range(i,len(exons)):
                left,right=exons[j]
                start=u if j==i else left
                take=min(right-start+1,rem)
                p.append((start,start+take-1))
                rem-=take
                if rem==0:
                    result.add(tuple(p))
                    break
    assert len(result)==max(0,total-k+1)
    return result


def verify():
    assert paths([(2,4),(8,10)],4)=={((2,4),(8,8)),((3,4),(8,9)),((4,4),(8,10))}
    assert paths([(1,10)],11)==set()
    assert paths([(2,4),(9,12)],2)&paths([(4,6),(9,10)],2)=={((9,10),)}


def run(cache,output):
    verify()
    data,strand=read(reference(cache))
    items=[];per=[]
    for name,other in FOCUS:
        a,b=GENES[name],GENES[other]
        same=strand[a]==strand[b]
        for k in [1,151,250,300]:
            candidate={t:paths(q,k) for t,q in data[a].items()}
            background=set().union(*(paths(q,k) for q in data[b].values()))
            allp=set().union(*candidate.values())
            frac=[]
            for tid,starts in candidate.items():
                share=len(starts&background)
                if starts:frac.append(share/len(starts))
                if k in [151,300]:
                    per.append(dict(gene=name,transcript=tid,other=other,same_strand=same,
                            span=k,paths=len(starts),shared=share,remaining=len(starts)-share))
            n=len(allp)
            s=len(allp&background)
            items.append(dict(gene=name,other=other,same_strand=same,span=k,transcripts=len(candidate),
                 long_enough=len(frac),distinct=n,shared=s,unshared=n-s,share=s/n,
                 isoform_min=min(frac),isoform_max=max(frac)))
    out=pd.DataFrame(items)
    print(out.round(4).to_string(index=False))
    publish(out,output,'geometry')
    publish(pd.DataFrame(per).sort_values(['gene','transcript','span']),output,'geometry_by_transcript')


if __name__=='__main__':
    if not __debug__:raise ValueError('Keep assertions enabled')
    run(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).with_name('results'))
