"""AR transcript-boundary provenance check. Report only count summaries and anonymous classes."""
from archive import *
from replication import design
from collections import defaultdict,Counter
import subprocess,re,ctypes as ct
import pandas as pd
import numpy as np
URL='https://rest.ensembl.org/sequence/id/ENST00000374690?type=cdna;content-type=text/x-fasta'
TRANS=bytes.maketrans(b'ACGT',b'TGCA')
def rc(v):return v.translate(TRANS)[::-1]
def reference(p):return b''.join(p.read_bytes().splitlines()[1:]).upper()
def main(a,W=24):
    assert W in (20,24,28)
    doc=fetch(URL,a.inputs/'AR_cdna.fasta');write(a.out/'boundary_reference.tsv',[doc])
    cds=reference(a.inputs/'AR.fasta');ref=reference(a.inputs/'AR_cdna.fasta')
    aa=reference(a.inputs/'P10275.fasta')
    start=ref.index(cds)
    repeat=re.search(b'Q{10,}',aa)
    q1,q2=[3*j for j in repeat.span()]
    # Each anchor has two disjoint seeds, so a single substitution preserves at least one.
    # Terminal alternative anchors skip the outermost codon as a sensitivity.
    anchors={
        'coding_start':(cds[:W],'before',0),
        'coding_end':(cds[-W:],'after',0),
        'coding_start_internal':(cds[3:3+W],'before',3),
        'coding_end_internal':(cds[-3-W:-3],'after',3),
        'repeat_left':(cds[q1-W:q1],'after',0),
        'repeat_right':(cds[q2:q2+W],'before',0)}
    starts={key:ref[start-20:start] if 'start' in key else ref[start+len(cds):start+len(cds)+20] for key in anchors}
    seeds=[x[j:j+10] for x,_,_ in anchors.values() for j in [0,W-10]]
    present=bytearray(1<<20)
    for seed in seeds+[rc(k) for k in seeds]:
        pos=0
        for b in seed:pos=pos*4+b'ACGT'.index(b)
        present[pos]=1
    template=bytes(present)
    dso=(a.inputs/'scan_candidates.so').resolve()
    src=Path(__file__).resolve().parent/'scan_candidates.cpp'
    subprocess.run(['g++','-std=c++17','-O3','-fPIC','-shared',str(src),'-o',str(dso)],check=True)
    op=ct.CDLL(str(dso)).candidates
    op.argtypes=[ct.c_char_p,ct.c_int,ct.c_int,ct.c_char_p,ct.c_void_p];op.restype=None
    def screen(seq,n,L):
        buf=np.empty(n,np.uint8)
        assert len(seq)==n*L and len(template)==1048576
        op(seq,n,L,template,buf.ctypes.data)
        return np.flatnonzero(buf)
    def matches(seq):
        for rev,s in enumerate([seq,rc(seq)]):
            for key,(anchor,orient,offset) in anchors.items():
                seen=set()
                for j in [0,W-10]:
                    seed=anchor[j:j+10]
                    v=s.find(seed)
                    while v!=-1:
                        loc=v-j
                        v=s.find(seed,v+1)
                        if loc in seen or loc<0 or loc+W>len(s):continue
                        seen.add(loc)
                        mismatch=sum(x!=y for x,y in zip(anchor,s[loc:loc+W]))
                        if mismatch>1:continue
                        k=loc-offset if orient=='before' else loc+W+offset
                        yield key,s,k,loc,orient,mismatch,rev
    # Test specificity against complete M25 annotated transcripts, retaining no sequence outputs.
    mouse=Counter()
    def consume(s):
        if len(s)==0 or not len(screen(s,1,len(s))):return
        for key,_,_,_,_,mismatch,_ in matches(s):
            mouse[(key,mismatch)]+=1
    with gzip.open(a.inputs/'gencode.vM25.transcripts.fa.gz','rb') as f:
        parts=[]
        for line in f:
            if line.startswith(b'>'):
                consume(b''.join(parts));parts=[]
            else:parts.append(line.strip().upper())
        consume(b''.join(parts))
    specificity=[dict(region=key,exact_matches=mouse[(key,0)],one_mismatch_matches=mouse[(key,1)]) for key in anchors]
    write(a.out/'boundary_specificity.tsv',specificity)
    batches=defaultdict(list)
    for row in csv.DictReader((a.out/'replication_ranges.tsv').open(),delimiter='\t'):batches[row['gsm']].append(row)
    labels=design(a);assert set(labels)==set(batches)
    terminal=[];repeats=[];through=[];den=[]
    for gsm,rows in sorted(batches.items()):
        series,arm=labels[gsm];ordinal=0;carry=b'';engine=zlib.decompressobj(31)
        source=dict(series=series,arm=arm,gsm=gsm)
        for r in sorted(rows,key=lambda q:int(q['start_byte'])):
            data=(a.inputs/r['filename']).read_bytes()
            assert hashlib.sha256(data).hexdigest()==r['sha256']
            lines=(carry+engine.decompress(data)).split(b'\n')
            n=(len(lines)-1)//4;carry=b'\n'.join(lines[4*n:])
            L=int(r['read_length'])
            yes=screen(b''.join(lines[1:4*n:4]),n,L)
            for i in yes:
                seq=lines[4*i+1];qual=lines[4*i+3]
                rid=ordinal+int(i)
                sides={}
                for key,s,k,loc,orient,mismatch,rev in matches(seq):
                    q=qual[::-1] if rev else qual
                    full={**source,'region':key,'mismatch':mismatch,'offset':k,'read':rid}
                    if key.startswith('coding_'):
                        low,high=(k-20,k) if orient=='before' else (k,k+20)
                        if low<0 or high>L:continue
                        neighbor=s[low:high]
                        if b'N' in neighbor:continue
                        mismatches=sum(x!=y for x,y in zip(neighbor,starts[key]))
                        floor=min(q[min(low,loc):max(high,loc+W)])-33
                        terminal.append({**full,'neighbor':neighbor,'matches_native':mismatches<=1,'Q20':floor>=20})
                    else:
                        j=k
                        if orient=='after':
                            while j+3<=L and s[j:j+3] in [b'CAA',b'CAG']:j+=3
                        else:
                            while j>=3 and s[j-3:j] in [b'CAA',b'CAG']:j-=3
                        length=abs(k-j)//3
                        if length<8:continue
                        floor=min(q[min(j,loc):max(j,loc+W)])-33
                        censored=(j<3 if orient=='before' else j+3>L)
                        allele=s[loc:loc+W];canonical_anchor=anchors[key][0]
                        altered=[idx for idx in range(W) if allele[idx]!=canonical_anchor[idx]]
                        differ_q=min([q[loc+idx]-33 for idx in altered],default=99)
                        insame=(allele[-3:] if orient=='after' else allele[:3]) in [b'CAA',b'CAG']
                        anchor_quality=min(q[loc:loc+W])-33
                        repeats.append({**full,'lower':length,'Q20':floor>=20,'censored':censored,
                            'allele':allele,'difference_Q30':differ_q>=30,'anchor_Q20':anchor_quality>=20,
                            'adjacent_Q':insame,'reverse':rev})
                        sides[key]=(k,mismatch,length,rev)
                if 'repeat_left' in sides and 'repeat_right' in sides:
                    u,v=sides['repeat_left'],sides['repeat_right']
                    if u[3]==v[3] and v[0]-u[0]==3*u[2]==3*v[2]:
                        through.append({**source,'pair_mismatch':u[1]+v[1],'visible':u[2],
                             'repeat_Q20':min((qual[::-1] if u[3] else qual)[u[0]:v[0]])>=53})
            ordinal+=n
            assert ordinal==int(r['cumulative_complete_reads'])
            del lines
        den.append({**source,'read_count':ordinal})
        print(gsm,ordinal,'records checked',flush=True)
    write(a.out/'boundary_denominators.tsv',den)
    suffix=[]
    tr=pd.DataFrame(terminal);rp=pd.DataFrame(repeats)
    if tr.empty or rp.empty:raise RuntimeError('Insufficient evidence to tabulate')
    for key,df in tr.groupby('region'):
        label='S' if 'start' in key else 'E'
        common=[k for k in df.neighbor.value_counts().index if df.loc[df.neighbor==k,'gsm'].nunique()>=2]
        code={x:label+str(i+1) for i,x in enumerate(common)}
        for (series,arm,neighbor),w in df.groupby(['series','arm','neighbor']):
            if neighbor not in code:continue
            exact=w[w.mismatch==0]
            quality=exact[exact.Q20]
            suffix.append(dict(series=series,arm=arm,region=key,class_id=code[neighbor],
                 native_neighbor=bool(w.matches_native.iloc[0]),records_at_most_one_mismatch=len(w),
                 exact=len(exact),exact_samples=exact.gsm.nunique(),exact_starts=exact.offset.nunique(),
                 Q20_exact=len(quality),Q20_samples=quality.gsm.nunique(),Q20_starts=quality.offset.nunique()))
    write(a.out/'boundary_classes.tsv',suffix)
    stats=[]
    for (series,arm,region),w in rp.groupby(['series','arm','region']):
        exact=w[w.mismatch==0]
        quality=exact[exact.Q20]
        stats.append(dict(series=series,arm=arm,region=region,reads_at_most_one_mismatch=len(w),exact=len(exact),
            exact_samples=exact.gsm.nunique(),exact_independent_offsets=exact.offset.nunique(),
            Q20_exact=len(quality),Q20_ge38=int((quality.lower>=38).sum()),
            exact_ge38=int((exact.lower>=38).sum()),exact_samples_ge38=exact.loc[exact.lower>=38,'gsm'].nunique(),
            greatest_observed_run=int(exact.lower.max()) if len(exact) else None))
    write(a.out/'repeat_boundaries.tsv',stats)
    variant=[];sensitivity=[]
    for region,rr in rp.groupby('region'):
        canonical=anchors[region][0]
        prefix='L' if region=='repeat_left' else 'R'
        alternatives=[k for k in rr.allele.value_counts().index if k!=canonical]
        codes={canonical:prefix+'0',**{k:prefix+str(i+1) for i,k in enumerate(alternatives)}}
        for (series,arm,allele),w in rr.groupby(['series','arm','allele']):
            v=w[w.difference_Q30]
            variant.append(dict(series=series,arm=arm,region=region,ref_or_alternative=codes[allele],
                 exact_reference=allele==canonical,observations=len(w),samples=w.gsm.nunique(),
                 distinct_offsets=w.offset.nunique(),anchor_Q20=w.anchor_Q20.sum(),
                 changed_base_Q30=v.shape[0] if allele!=canonical else None,
                 changed_base_Q30_samples=v.gsm.nunique() if allele!=canonical else None,
                 adjacent_Q=w.adjacent_Q.any(),lower_run_max=w.lower.max(),ge38=(w.lower>=38).sum(),
                 ge38_Q20=((w.lower>=38)&w.Q20).sum(),truncated=w.censored.sum()))
        for (series,arm),w in rr.groupby(['series','arm']):
            sensitivity.append(dict(series=series,arm=arm,region=region,records=len(w),truncated=w.censored.sum(),
                 lower_ge12=(w.lower>=12).sum(),lower_ge20=(w.lower>=20).sum(),lower_ge30=(w.lower>=30).sum(),
                 lower_ge35=(w.lower>=35).sum(),lower_ge38=(w.lower>=38).sum()))
    write(a.out/'repeat_flank_classes.tsv',variant)
    write(a.out/'repeat_lower_bounds.tsv',sensitivity)
    unique=[]
    for (series,arm),w in rp.groupby(['series','arm']):
        u=w.drop_duplicates(['gsm','read'])
        distinct=w[(w.mismatch>0)&w.difference_Q30].drop_duplicates(['gsm','read'])
        unique.append(dict(series=series,arm=arm,width=W,read_records=len(u),n_samples=u.gsm.nunique(),
                       exact_reference_records=len(w[w.mismatch==0].drop_duplicates(['gsm','read'])),
                       high_quality_alternative_records=len(distinct),high_quality_alternative_samples=distinct.gsm.nunique(),
                       largest_exact_Q_run=w.lower.max(),largest_Q20_run=w.loc[w.Q20,'lower'].max() if w.Q20.any() else None,
                       records_ge38=len(w[w.lower>=38].drop_duplicates(['gsm','read']))))
    write(a.out/'repeat_unique.tsv',unique)
    if through:
        pd.DataFrame(through).groupby(['series','arm','pair_mismatch','visible','repeat_Q20']).size().rename('records').reset_index().to_csv(a.out/'repeat_spanning.tsv',sep='\t',index=False)
    else:(a.out/'repeat_spanning.tsv').write_text('series\tarm\tpair_mismatch\tvisible\trecords\n')
if __name__=='__main__':main(arguments())
