"""Test mouse array probe identity using a frozen mouse transcriptome.
Scans the two strands of each selected probe for ungapped matches with
up to two mismatches. No sequences are emitted.
"""
import sys,bisect,re
from collections import defaultdict
from shared import *

def transcriptome(path):
    seq=bytearray()
    starts=[];info=[]
    with gzip.open(path,'rb') as f:
        for r in f:
            if r.startswith(b'>'):
                q=r.decode().split()
                tags=dict(t.split(':',1) for t in q[1:] if ':' in t)
                assert 'gene' in tags
                seq.extend(b'|')
                starts.append(len(seq))
                info.append((tags['gene'],tags.get('gene_symbol',''),q[0][1:]))
            else:seq.extend(r.strip().upper())
    return bytes(seq)+b'|',starts,info

def hits(ref,v):
    # Any ungapped match with <=2 errors has at least one exact third.
    found={}
    for strand,w in [('+',v),('-',v.translate(bytes.maketrans(b'ACGT',b'TGCA'))[::-1])]:
        for k in range(3):
            i=k*len(w)//3
            s=w[i:(k+1)*len(w)//3]
            j=-1
            while (j:=ref.find(s,j+1))>=0:
                z=j-i
                if z<0:continue
                r=ref[z:z+len(w)]
                if len(r)!=len(w) or b'|' in r or b'N' in r:continue
                e=sum(a!=b for a,b in zip(w,r))
                if e<=2:found[z,strand]=e
    return found

def run(folder,out):
    files=source(folder,{'mouse102',*PLATFORMS.values()})
    ref,starts,info=transcriptome(files['Mus_musculus.GRCm38.cdna.all.fa.gz'])
    assert hits(b'|AAAAAAGTCCT|',b'ATAAGAGTCCT')[(1,'+')]==2
    rows=[];details=[]
    for g in PLATFORMS.values():
        x=platform(files,g)
        sel=x.loc[x.GENE_SYMBOL.isin(TARGETS)]
        for pid,v in sel.iterrows():
            probe=v.SEQUENCE.upper().encode()
            assert re.fullmatch(b'[AGCT]+',probe)
            by=defaultdict(list)
            for (pos,strand),err in hits(ref,probe).items():
                gid,sym,tr=info[bisect.bisect_right(starts,pos)-1]
                by[(gid,sym,strand)].append((err,tr))
            for (gid,sym,strand),values in sorted(by.items()):
                details.append(dict(platform=g,probe=pid,label=v.GENE_SYMBOL,gene=gid,symbol=sym,
                                  direction=strand,minimum_mismatches=min(q[0] for q in values),
                                  exact_transcripts=len(set(tr for n,tr in values if n==0)),
                                  transcripts_within_two=len(set(tr for n,tr in values))))
            exact={gid for (gid,sym,st),vv in by.items() if any(n==0 for n,_ in vv)}
            target={gid for (gid,sym,st),vv in by.items() if sym.lower()==v.GENE_SYMBOL.lower()}
            all_hits={k[0] for k in by}
            rows.append(dict(platform=g,probe=pid,label=v.GENE_SYMBOL,length=len(probe),exact_genes=len(exact),
                             exact_intended=len(exact&target),other_genes_within_two=len(all_hits-target),
                             unique_intended=(len(exact&target)==1 and len(all_hits)==1),
                             n_near_genes=len(all_hits),closest=min((n for vv in by.values() for n,t in vv),default='>2')))
        print(g,len(sel),flush=True)
    write(out,'probe_check',rows)
    write(out,'probe_hits',details)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable checks')
    run(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else HERE/'results')
