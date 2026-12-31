"""Multiplicity of exact matches in 328 previously selected putative Mid1 mouse fragments.
No sequence output. Counts condition on the original transcriptional screen.
"""
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd
import sys,hashlib
from genome_map import words,rev
from strand_ref import prepare,K,GENES
from strand_count import assignment,region_rows,flags
from strand_select import candidates
from source import save

def classify(names,n,labels):
    idx={k:j for j,k in enumerate(names)}
    tags={}
    for w,label in labels.items():
        j=idx[min(w,rev(w))]
        p,q,r,s,t=n['ref'][j].tolist()
        v,z=n['br'][j,:2].tolist()
        copies=p+q+r+s+t
        # Junctions may have no contiguous genomic match.
        if not label['any_splice']:assert p>0,(j,p)
        tags[w]=dict(old_one=(copies==1 and p==1),old_XY=(p==1 and r==1 and copies==2),
           old_local=(p>0 and q+s+t==0),old_Xsingle=(p==1 and q==0),
           old_outside=(q+s+t>0),autosome_or_other=t>0,old_multiple=copies>=3,
           old_repeat=copies>=10,old_high=copies>=100,
           unmapped=copies==0,splice=label['splice'],br_once=v+z==1,
           br_repeat=v+z>=10,br_single_rep=v==1 and z==0,br_any=v+z>0,
           shared_once=(p==1 and q+s+t==0 and r<=1 and v+z==1),
           one_X_near_br_le1=(p==1 and q+s+t==0 and r<=1 and v+z<=1),
           coding=label['parts']=={'CDS'},untranslated=label['parts']=={'tail'})
    return tags

def describe(pair,lookup,tags):
    # The gene-only rule used to calculate original orientation.
    a,b=([v for v in lookup.iter(s) if not v[1][2]] for s in [pair[:101],pair[101:]])
    assert a or b
    d={}
    for key in next(iter(tags.values())):
        x,y=([i for i,(o,w,q) in r if tags[w][key]] for r in [a,b])
        strong,both=flags(x,y)
        d['all_'+key]=int(len(x+y)==len(a+b))
        d[key]=int(bool(x or y));d['strong_'+key]=int(strong);d['both_'+key]=int(both)
    return d

def run(glia,ind,work,ws,out):
    folder=Path(__file__).resolve().parent/'results'
    names,_,h,_=words(glia,ind)
    n=np.load(Path(ws)/'word_counts.npz')
    assert h==str(n['wordsha']) and str(n['dna'])==pd.read_csv(folder/'genome_source.csv').iloc[0].sha256
    primary,lookup,_,_,labels,classes,_,_=prepare(glia,ind)
    tags=classify(names,n,labels)
    blocks=pd.read_csv(folder/'strand_selection.csv')
    assert len(blocks)==126 and len(set(blocks.run))==42
    rows=[]
    for k in blocks.itertuples():
        digest=hashlib.sha256()
        for pair in candidates(work,k.run,k.block-1):
            digest.update(pair)
            s=pair.decode('ascii')
            if not (lookup.iter(s[:101]) or lookup.iter(s[101:])):continue
            a,b=([v for v in primary.iter(z) if v[1][0] in GENES] for z in [s[:101],s[101:]])
            pr=assignment(a,b)
            if not pr or pr[0]!='Mid1':continue
            u,=[v for v in region_rows(s,lookup,labels,classes,pr) if v['policy']=='gene']
            d=describe(s,lookup,tags)
            assert d['splice']==u['junction']
            rows.append(dict(gsm=k.gsm,orientation=u['orientation'],region=u['region'],
                     strong=int(u['strong']),both=int(u['both']),n=1,**d))
        assert k.selected_sha256==digest.hexdigest()
    frame=pd.DataFrame(rows)
    assert frame.orientation.value_counts().to_dict()==dict(opposite=149,sense=179)
    prev=pd.read_csv(folder/'strand_by_sample.csv').query("policy=='gene'")
    x=frame.groupby(['gsm','orientation'])[['n','strong','both']].sum().sort_index()
    y=prev.set_index(['gsm','orientation'])[['any_pair','strong','both']].sort_index()
    assert x.index.equals(y.index) and (x.to_numpy()==y.to_numpy()).all()
    for dest,by in [('genome_strand',['orientation']),('genome_regions',['orientation','region']),('genome_samples',['orientation','gsm'])]:
        v=frame.groupby(by,sort=True).sum(numeric_only=True).reset_index()
        save(out,dest,v)
        if dest=='genome_strand':
            print(v.iloc[:,:5].to_string(index=False))
            print(v[['orientation']+list(next(iter(tags.values())))].T.to_string())

if __name__=='__main__':run(*sys.argv[1:])
