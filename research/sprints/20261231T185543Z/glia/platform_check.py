"""Reassign Mouse430_2 probes to exact annotated transcript hits.
Only set-level identifiers, counts and gene labels are published.
"""
from pathlib import Path
import sys,gzip,csv,itertools,struct
import numpy as np
import pandas as pd
import ahocorasick
from nuclei import checked,save
from chip_reader import read,coords

DATA='mouse4302probe_2.18.0.tar.gz'
REF='Mus_musculus.GRCm38.cdna.all.fa.gz'
Q='GSE39865'
SIX=['Asic2','Fam155a','Kcnip4','Cntnap2','Nrxn3','Grip1']
def annotation(folder):
    with gzip.open(checked(folder,'GPL1261.annot.gz'),'rt') as f:
        for line in f:
            if line.startswith('!platform_table_begin'):break
        a=pd.read_csv(f,sep='\t',dtype=str,comment='!',quoting=csv.QUOTE_NONE,
                      keep_default_na=False,usecols=['ID','Gene symbol','Gene ID'])
    assert a.ID.is_unique
    return a.set_index('ID')

def scan(folder,cache,out):
    a=annotation(folder)
    binary=checked(folder,DATA)
    _,names=coords(binary)
    sets=read(binary,None)
    flat=[piece for values in sets.values() for piece in values]
    assert len(flat)==496468 and len(sets)==45101
    assert np.array_equal(names,np.repeat(list(sets),[len(v) for v in sets.values()]))
    print('Read all array probe sets.',flush=True)
    # Duplicate probes can recur within or across sets.
    unique={v:i for i,v in enumerate(dict.fromkeys(flat))}
    engine=ahocorasick.Automaton(ahocorasick.STORE_INTS)
    for s,i in unique.items():engine.add_word(s.decode(),i)
    engine.make_automaton()
    multi=[None]*len(unique)
    labels={}
    rev=str.maketrans('ACGT','TGCA')
    print('Distinct probes',len(unique),flush=True)
    with gzip.open(checked(folder,REF),'rt') as fa:
        records=itertools.groupby(fa,key=lambda s:s.startswith('>'))
        n=0
        for is_header,lines in records:
            if is_header:
                h,=lines
                tags=dict(v.split(':',1) for v in h.split() if ':' in v)
                gene=tags['gene']
                labels[gene]=tags.get('gene_symbol','')
                n+=1
            else:
                forward=''.join(x.strip().upper() for x in lines)
                for seq in (forward,forward.translate(rev)[::-1]):
                    for pos,i in engine.iter(seq):
                        v=multi[i]
                        if v is None:multi[i]=gene
                        elif v!=gene:multi[i]='multi'
    print('Transcripts scanned',n,flush=True)
    rows=[];sub=[];k=0
    for probe,oligos in sets.items():
        key=a.loc[probe,'Gene symbol'] if probe in a.index else ''
        hits=[multi[unique[v]] for v in oligos]
        counts={v:hits.count(v) for v in sorted(set(hits)-{'multi',None})}
        nbest=max(counts.values(),default=0)
        best=next((v for v in counts if counts[v]==nbest),'')
        off=sum(counts.values())-nbest
        gene=labels.get(best,'')
        # Main definition requires at least 7 exclusive hits, no competing gene, no ambiguous hits.
        ok=nbest>=7 and off==0 and 'multi' not in hits and bool(gene)
        rows.append(dict(probe=probe,platform=key,gene=gene,gene_id=best,oligos=len(hits),
            unique_best=nbest,other_gene=off,ambiguous=hits.count('multi'),unmapped=hits.count(None),
            eligible=ok))
        sub.extend([v==best for v in hits])
        k+=len(hits)
    d=pd.DataFrame(rows)
    assert k==len(names)
    d.to_csv(Path(cache)/'chip_assignment.tsv.gz',index=False,sep='\t')
    np.save(Path(cache)/'chip_best.npy',np.asarray(sub,bool),allow_pickle=False)
    six=d.gene.isin(SIX)|d.platform.isin(SIX)
    save(out,'chip_targets',d[six])
    save(out,'chip_coverage',[dict(probe_sets=len(sets),positions=len(flat),distinct=len(unique),transcripts=n,
       primary_sets=d.eligible.sum(),genes=d.loc[d.eligible,'gene_id'].nunique(),
       primary_names=d.loc[d.eligible,'gene'].nunique(),
       old_and_new_label_match=((d.platform==d.gene)&d.eligible).sum())])
    print(d[six].to_string(index=False))

if __name__=='__main__':
    assert __debug__ and len(sys.argv)==4
    scan(*sys.argv[1:])
