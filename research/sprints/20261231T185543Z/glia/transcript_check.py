"""Reference coverage of previously published expression measurements.
Evaluates existing probes and a published measurement. No sequence or assay designs exported.
"""
from pathlib import Path
import sys,io,gzip,hashlib,re,itertools,collections
import xml.etree.ElementTree as ET
import numpy as np
import pandas as pd
import ahocorasick
from nuclei import checked,save
from platform_check import REF,DATA,SIX
from chip_reader import read
from cord_array import status

TX={'Ensembl102':REF,
    'Ensembl116':'Mus_musculus.GRCm39.cdna.all.fa.gz',
    'RefSeq39':'GCF_000001635.27_GRCm39_rna.fna.gz'}
NAMES=SIX+['Mid1','Uts2','Vip','Calca','Calcb','Ucn']
PAIR='Ogura_Fig1c'
COMP=str.maketrans('ACGT','TGCA')

def old_assay(folder):
    xml=checked(folder,'PMC9276699.xml')
    body=''.join(ET.parse(xml).getroot().itertext())
    hit,=re.findall(r"Mid1 forward/reverse, 5'-([ACGT]+)-3'/5'-([ACGT]+)-3'",body)
    return hit[0],hit[1].translate(COMP)[::-1]

def targets(folder,cache):
    x,_,_=status(cache)
    keep=x[x.gene.isin(NAMES)|x.platform.isin(NAMES)]
    keys=dict(zip(keep.probe,keep.gene.where(keep.gene.isin(NAMES),keep.platform)))
    assert len(keys)==26
    bits=read(checked(folder,DATA),set(keys))
    keys[PAIR]='Mid1'
    seqs={k:[s.decode() for s in vs] for k,vs in bits.items()}
    seqs[PAIR]=old_assay(folder)
    return keys,seqs

def patterns(seqs):
    match=collections.defaultdict(list)
    for probe,items in seqs.items():
        for i,item in enumerate(items):
            match[item].append((probe,i,1))
            match[item.translate(COMP)[::-1]].append((probe,i,-1))
    automaton=ahocorasick.Automaton()
    for item,attrs in match.items():automaton.add_word(item,attrs)
    automaton.make_automaton()
    return automaton

def info(head,label):
    tx=head.split()[0][1:]
    if label.startswith('Ensembl'):
        tags=dict((v.split(':',1)) for v in head.split() if ':' in v)
        name=tags.get('gene_symbol',tags['gene'])
        g=tags['gene']
        kind=tags['transcript_biotype']
        return tx,('Fam155a' if name=='Nalf1' else name),g,kind,kind=='protein_coding'
    names=re.findall(r'\(([^() ]+)\)(?:,| )',head)
    name=next((v for v in reversed(names) if v in NAMES),names[-1] if names else tx)
    kind=tx[:2]
    return tx,('Fam155a' if name=='Nalf1' else name),name,kind,kind in ('NM','XM')

def scan(folder,code,file,auto):
    count=0;rows=[];in_locus=collections.defaultdict(list)
    with gzip.open(checked(folder,file),'rt') as f:
        for head,z in itertools.groupby(f,key=lambda s:s.startswith('>')):
            if head:
                title,=z
                title=title.strip()
                count+=1
                tx,name,g,kind,coding=info(title,code)
                if name in NAMES:in_locus[name].append((tx,coding))
                continue
            text=''.join(s.strip() for s in z).upper()
            found=collections.defaultdict(list)
            for j,attrs in auto.iter(text):
                for a,i,orient in attrs:found[a].append((i,orient,j))
            for a,hits in found.items():
                seen={i for i,o,j in hits}
                forward={i for i,o,j in hits if o>0}
                reverse={i for i,o,j in hits if o<0}
                if a==PAIR:
                    if not any(i==0 and o==1 and i2==1 and o2==1 and j<j2 for i,o,j in hits
                               for i2,o2,j2 in hits):continue
                rows.append(dict(reference=code,probe=a,name=name,source_id=g,tx=tx,biotype=kind,
                           coding=coding,n=len(seen),forward=len(forward),reverse=len(reverse),
                           repeated=len(hits)-len(seen),indices=seen))
    return pd.DataFrame(rows),count,in_locus

def union(table):
    return len(set().union(*table.indices))

def run(folder,cache,out):
    keys,seqs=targets(folder,cache)
    engine=patterns(seqs)
    totals=[];coverage=[];detail=[]
    for ref,file in TX.items():
        y,count,loci=scan(folder,ref,file,engine)
        txs=set(y.loc[y.probe.eq(PAIR),'tx'])
        assert all(loci[k] for k in NAMES),[k for k in NAMES if not loci[k]]
        totals.append(dict(reference=ref,transcripts=count,n_measurements=len(keys)))
        print(ref,count,len(y),flush=True)
        for key,name in sorted(keys.items()):
            r=y[y.probe.eq(key)]
            relevant=r[r.name==name]
            cross=r[r.name!=name]
            coding=relevant[relevant.coding]
            accepted=relevant[relevant.n>=7] if key!=PAIR else relevant
            def top(a):return 0 if a.empty else a.n.max()
            coverage.append(dict(reference=ref,probe=key,gene=name,n_items=len(seqs[key]),
                        annotated=len(loci[name]),annotated_coding=sum(v[1] for v in loci[name]),
                        any_transcript=union(r),intended=union(relevant),any_coding_intended=union(coding),
                        max_in_one=top(relevant),max_in_one_coding=top(coding),
                        accepted=len(accepted),accepted_coding=accepted.coding.sum(),
                        also_PCR=len(txs&set(accepted.tx)),max_elsewhere=top(cross),any_elsewhere=union(cross),
                        other_names='|'.join(sorted(set(cross.name)))[:180]))
            if name=='Mid1' or name in ('Uts2','Calca','Calcb','Ucn','Vip'):
                detail.extend(r.drop(columns='indices').assign(same_PCR=r.tx.isin(txs)).to_dict('records'))
        if ref=='Ensembl102':
            orig=y[y.probe.eq('1438239_at')]
            assert len(orig)==1 and orig.iloc[0].tx=='ENSMUST00000143815.1' and orig.iloc[0].n==10
    save(out,'transcript_reference',totals)
    save(out,'transcript_measurement',coverage)
    save(out,'transcript_detail',detail)
if __name__=='__main__':
    assert __debug__ and len(sys.argv)==4
    run(*sys.argv[1:])
