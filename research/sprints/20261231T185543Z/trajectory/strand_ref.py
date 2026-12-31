"""Spatial annotation of the existing mouse RNA screen. No sequence strings exported."""
from pathlib import Path
from collections import defaultdict,Counter
from functools import lru_cache
import sys,gzip,itertools,re,hashlib
from strand_select import NAMES,LOCUS,inputs
from marker_reads import K,rev,records,GENES
from source import checked,save
import word_check
import pandas as pd

REGIONS='GCF_000001635.26_GRCm38.p6_assembly_regions.txt'
GTF='Mus_musculus.GRCm38.102.gtf.gz'
TX='ENSMUST00000036753.11'
OLD='ENSMUST00000143815.1'
CHR='X'
def boundaries(folder):
    lines=[s.split() for s in checked(folder,REGIONS).read_text().splitlines() if s.startswith('PAR\t')]
    limits={s[1]:(int(s[2]),int(s[3])) for s in lines}
    assert limits=={'X':(169969759,170931299),'Y':(90745845,91644698)}
    return limits

def gene_model(folder):
    limits=boundaries(folder)
    model=defaultdict(list)
    with gzip.open(checked(folder,GTF),'rb') as f:
        for raw in f:
            if not raw.startswith(b'X\t') or b'ENSMUSG00000035299"' not in raw:continue
            fields=raw.decode().rstrip().split('\t')
            if fields[2] not in {'exon','CDS'}:continue
            assert fields[6]=='+'
            tags=dict(re.findall(r'(\S+) "([^"]+)"',fields[8]))
            assert tags['gene_name']=='Mid1' and tags['gene_id']=='ENSMUSG00000035299'
            key=tags['transcript_id']+'.'+tags['transcript_version']
            model[key,fields[2]].append(tuple(map(int,fields[3:5])))
    exons={k:sorted(v) for (k,c),v in model.items() if c=='exon'}
    assert len(exons)==15 and len(exons[TX])==10
    coding=sorted(model[TX,'CDS'])
    assert len(coding)==9
    assert all(b<limits[CHR][0] for a,b in exons[TX][:3])
    assert all(a>=limits[CHR][0] for a,b in exons[TX][3:])
    # Use a single coding isoform as an explicit coordinate reference.
    # Every interval is inclusive and 1-based in the GRCm38 assembly.
    side={}
    for k,v in exons.items():
        for a,b in v:
            for i in range(a,b+1):side[i]='X_unique' if i<limits[CHR][0] else 'PAR'
    features={i:'other_annotated' for i in side}
    for i,(a,b) in enumerate(exons[TX],1):
        for j in range(a,b+1):
            assert features[j]=='other_annotated'
            features[j]='leader' if j<coding[0][0] else 'CDS' if j<=coding[-1][1] else 'tail'
    assert sum(b-a+1 for a,b in coding)==sum(k=='CDS' for k in features.values())
    return exons,side,features

def dna_locations(glia,ind):
    exons,side,feat=gene_model(ind)
    mrna={}
    # The cDNA reference includes the processed transcripts at this coding locus.
    with gzip.open(inputs(glia,ind)[0],'rt') as f:
        for head,it in itertools.groupby(f,lambda v:v.startswith('>')):
            if head:
                h,=it
                key=h[1:].split(' ',1)[0]
                continue
            if key in exons:
                mrna[key]=''.join(it).replace('\n','').upper()
    assert set(mrna)==set(exons)
    locations=defaultdict(set);txs=defaultdict(set);bases={}
    for tid,intervals in exons.items():
        s=mrna[tid]
        coords=[i for a,b in intervals for i in range(a,b+1)]
        assert len(s)==len(coords) and coords==sorted(set(coords))
        for i,b in zip(coords,s):assert bases.setdefault(i,b)==b
        for i in range(len(s)-K+1):
            w=s[i:i+K]
            if 'N' in w or len(set(w))<3:continue
            pos=tuple(coords[i:i+K])
            locations[w].add(pos)
            txs[w].add(tid)
    assert len(locations)==6687
    return exons,side,feat,locations,txs

def local_words(glia,ind):
    exons,side,features,locations,txs=dna_locations(glia,ind)
    labels={}
    for w,sets in locations.items():
        sides=frozenset(side[i] for z in sets for i in z)
        parts=frozenset(features[i] for z in sets for i in z)
        # Eight bases on either side of a non-contiguous coordinate in the same word.
        def spans(z):return any(z[i]!=z[i-1]+1 for i in range(8,len(z)-7))
        unambiguous=all(spans(z) for z in sets)
        any_splice=any(z[-1]-z[0]+1>K for z in sets)
        tagged=[k for k,(a,b) in enumerate(exons[TX],1) if any(a<=i<=b for z in sets for i in z)]
        labels[w]=dict(sides=sides,parts=parts,splice=unambiguous,any_splice=any_splice,
            ref_exons=frozenset(tagged),many=len(sets)>1,ref=TX in txs[w],old=OLD in txs[w],
            min_base=min(z[0] for z in sets),max_base=max(z[-1] for z in sets))
    return exons,labels

def targets(files):
    owners=defaultdict(set)
    classes=defaultdict(set)
    links=defaultdict(set)
    for gid,sym,bio,s in records(files):
        if sym not in NAMES:continue
        links[sym].add(gid)
        for i in range(len(s)-K+1):
            w=s[i:i+K]
            if 'N' in w or len(set(w))<3:continue
            owners[w].add((gid,sym,1));owners[rev(w)].add((gid,sym,-1))
            if sym in LOCUS:
                classes[sym,w].add('coding' if bio=='protein_coding' else 'other')
    assert len(owners)==731032 and set(links)==set(NAMES)
    # Every old panel symbol denotes one gene. A new ambiguous label is allowed
    # to supply shared sequence only and cannot enter the unique series.
    assert all(len(links[k])==1 for k in GENES+LOCUS)
    finder=word_check.Automaton()
    for w in owners:finder.add_word(w,w)
    # Retain IDs for competing transcripts and whether present on the same strand.
    for gid,sym,_,s in records(files):
        if sym in NAMES:continue
        g=sym or gid
        for j,w in finder.iter(s):
            owners[w].add((gid,g,1))
            owners[rev(w)].add((gid,g,-1))
    return owners,classes,links

def prepare(glia,ind):
    exons,labels=local_words(glia,ind)
    owners,classes,links=targets(inputs(glia,ind))
    total=Counter()
    primary=word_check.Automaton()
    region=word_check.Automaton()
    for w,occ in owners.items():
        if len(occ)==1:
            _,sym,o=next(iter(occ))
            if sym in NAMES and len(links[sym])==1:
                primary.add_word(w,(sym,o))
                if o==1:total[sym]+=1
        if any(g=='Mid1' for gid,g,o in occ):
            oset={o for _,g,o in occ if g=='Mid1'}
            if len(oset)>1:continue
            o,=oset
            cw=w if o==1 else rev(w)
            competing=frozenset((g,j*o) for _,g,j in occ if g!='Mid1')
            region.add_word(w,(o,cw,competing))
    assert total['Mid1']==4586 and total['Erdr1']==376
    assert len(region)==2*6687
    return primary,region,total,exons,labels,classes,owners,links

def summarize(out,prepared):
    primary,region,total,exons,labels,classes,owners,links=prepared
    data=[]
    for g in NAMES:
        data.append(dict(gene=g,ids=' '.join(sorted(links[g])),usable=total[g],one_identifier=len(links[g])==1))
    save(out,'strand_usable',data)
    intervals=[]
    for k in [TX,OLD]:
        for j,(a,b) in enumerate(exons[k],1):
            intervals.append(dict(transcript=k,exon=j,chromosome=CHR,start=a,end=b,bases=b-a+1,
                region='X_unique' if b<169969759 else 'PAR'))
    save(out,'strand_exons',intervals)
    parts=Counter()
    for w,v in labels.items():
        others=' '.join(sorted({g+(' (opposite)' if j==-1 else '') for _,g,j in owners[w] if g!='Mid1'}))
        parts[','.join(sorted(v['sides'])),','.join(sorted(v['parts'])),v['ref'],v['old'],v['splice'],v['many'],others or 'none']+=1
    rows=[dict(region=r,feature=p,reference=m,processed=o,junction=j,multiple_paths=x,
                competing=t,words=v) for (r,p,m,o,j,x,t),v in sorted(parts.items())]
    assert sum(z['words'] for z in rows if z['competing']=='none')==total['Mid1']
    save(out,'strand_opportunities',rows)

def run(glia,ind,out):
    prepared=prepare(glia,ind)
    summarize(out,prepared)
if __name__=='__main__':run(*sys.argv[1:])
