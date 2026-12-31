"""Re-count orientation and exon support of mouse Mid1 in fixed public read subsets.
Only aggregate observations are released. Sense labels assume reverse-stranded pairs.
"""
from collections import defaultdict,Counter
from pathlib import Path
import sys,hashlib
import pandas as pd
import numpy as np
from strand_ref import prepare,summarize,NAMES,GENES,LOCUS,K
from strand_select import candidates
from read_union import joined
from sra_blocks import HERE,check_runs
from source import save

def flags(a,b):
    # Separated exact matches on one read or at least one match on each mate.
    paired=bool(a and b)
    def sep(v):return bool(v and v[-1]-v[0]>=K)
    return paired or sep(a) or sep(b),paired

def assignment(a,b):
    genes={g for j,(g,o) in a+b}
    if len(genes)!=1:return None
    orientations={o for j,(g,o) in a}|{-o for j,(g,o) in b}
    key='mixed' if len(orientations)>1 else ('forward' if 1 in orientations else 'reverse')
    strong,both=flags([q[0] for q in a],[q[0] for q in b])
    return next(iter(genes)),Counter(dict(any_pair=1,strong_pair=int(strong),both_mates=int(both),
      read_1=int(bool(a)),read_2=int(bool(b)),**{key:1,'strong_'+key:int(strong),'both_'+key:int(both)}))

def region_rows(frag,lookup,labels,classes,pr):
    left=lookup.iter(frag[:101]);right=lookup.iter(frag[101:])
    if not (left or right):return
    for policy in ('gene','region'):
        if policy=='gene':
            if not pr or pr[0]!='Mid1':continue
            a=[r for r in left if not r[1][2]]
            b=[r for r in right if not r[1][2]]
            assert a or b
        else:a,b=left,right
        allhits=a+b
        o={e[0] for j,e in a}|{-e[0] for j,e in b}
        orientation='mixed' if len(o)>1 else 'opposite' if 1 in o else 'sense'
        strong,both=flags([j for j,e in a],[j for j,e in b])
        if policy=='gene':
            assert pr[1]['strong_pair']==strong and pr[1]['both_mates']==both
            assert pr[1][dict(mixed='mixed',opposite='forward',sense='reverse')[orientation]]==1
        ws={w for j,(d,w,q) in allhits}
        v=[labels[w] for w in ws]
        side=frozenset.union(*(r['sides'] for r in v))
        part=frozenset.union(*(r['parts'] for r in v))
        exons=frozenset.union(*(r['ref_exons'] for r in v))
        has_x=any(r['sides']=={'X_unique'} for r in v)
        has_par=any(r['sides']=={'PAR'} for r in v)
        x_cds=any(r['sides']=={'X_unique'} and r['parts']=={'CDS'} for r in v)
        par_cds=any(r['sides']=={'PAR'} and r['parts']=={'CDS'} for r in v)
        tail=any(r['sides']=={'PAR'} and r['parts']=={'tail'} for r in v)
        contains_splice=any(r['splice'] for r in v)
        crosses=any(r['splice'] and len(r['sides'])==2 for r in v)
        shared_any=any(q for j,(d,w,q) in allhits)
        any_unique=any(not q for j,(d,w,q) in allhits)
        shared_ps=any('Mid1-ps1' in {k for k,r in q} for j,(d,w,q) in allhits)
        shared_opp=any(r<0 for j,(d,w,q) in allhits for k,r in q)
        def word_strength(pred):
            u=[j for j,(d,w,q) in a if pred(labels[w])]
            t=[j for j,(d,w,q) in b if pred(labels[w])]
            return flags(u,t)[0]
        strongx=word_strength(lambda r:r['sides']=={'X_unique'})
        strongxc=word_strength(lambda r:r['sides']=={'X_unique'} and r['parts']=={'CDS'})
        strongp=word_strength(lambda r:r['sides']=={'PAR'})
        strongtail=word_strength(lambda r:r['parts']=={'tail'})
        side='bridge' if len(side)>1 else next(iter(side))
        if len(part)==1:f=next(iter(part))
        elif 'CDS' in part:f='including_CDS'
        else:f='mixed'
        old=any(r['old'] for r in v)
        old_specific=any(r['old'] and r['parts']=={'other_annotated'} for r in v)
        key='none' if not exons else ','.join(map(str,sorted(exons)))
        # The local block ID and fragment are used only for deduplication, never written.
        yield dict(policy=policy,orientation=orientation,region=side,feature=f,ref_exons=key,
             strong=strong,both=both,any_coding_only=any(classes['Mid1',w]=={'coding'} for w in ws),
             any_other_only=any(classes['Mid1',w]=={'other'} for w in ws),
             any_unshared=any_unique,any_x=has_x,any_par=has_par,x_cds=x_cds,par_cds=par_cds,tail=tail,
             junction=contains_splice,bridge_junction=crosses,reference_any=any(r['ref'] for r in v),
             reference_all=all(r['ref'] for r in v),processed=old,processed_other=old_specific,
             shared=shared_any,shared_pseudogene=shared_ps,shared_opposite=shared_opp,
             strong_x=strongx,strong_x_cds=strongxc,strong_par=strongp,strong_tail=strongtail,
             distinct_words=len(ws),word_hits=len(allhits),first=min(t['min_base'] for t in v),
             last=max(t['max_base'] for t in v),fragment=frag)

def scan(key,rec,work,original,prepared):
    primary,lookup,_,_,labels,classes,_,_=prepared
    d=Path(work)/key
    table=pd.read_csv(d/'selection.csv').set_index('block')
    old=defaultdict(Counter);broad=defaultdict(Counter);locus=[]
    for i in range(3):
        ref=table.loc[i+1]
        assert ref.run==key and rec['gsm']==ref.gsm
        assert ref.reads_sha256==original.loc[key,i+1].concatenated_read_sha256
        assert ref.words_sha256==(d/'finished').read_text().strip()
        digest=hashlib.sha256()
        n=0
        for pair in candidates(work,key,i):
            digest.update(pair)
            n+=1
            s=pair.decode('ascii')
            a=primary.iter(s[:101]);b=primary.iter(s[101:])
            pr=None
            if a or b:
                v=assignment(a,b)
                if v:broad[v[0]].update(v[1])
                u=[r for r in a if r[1][0] in GENES]
                t=[r for r in b if r[1][0] in GENES]
                pr=assignment(u,t)
                if pr:old[i+1,pr[0]].update(pr[1])
            for r in region_rows(s,lookup,labels,classes,pr):
                locus.append(dict(run=key,gsm=rec['gsm'],series=rec['series'],block=i+1,**r))
        assert digest.hexdigest()==ref.selected_sha256 and n==ref.chosen
    return table.reset_index(),old,broad,locus

def collapse(rows,keys):
    fields='strong both any_coding_only any_other_only any_unshared any_x any_par x_cds par_cds tail junction bridge_junction reference_any reference_all processed processed_other shared shared_pseudogene shared_opposite strong_x strong_x_cds strong_par strong_tail'.split()
    out=[]
    for k,t in rows.groupby(keys,sort=True):
        # Unique sequences here are distinct paired strings even across library IDs.
        out.append(dict(zip(keys,k),any_pair=len(t),distinct=t.fragment.nunique(),
            distinct_by_library=len(t.drop_duplicates(['gsm','fragment'])),libraries=t.gsm.nunique(),
            **t[fields].sum().to_dict(),median_distinct_words=t.distinct_words.median(),median_hits=t.word_hits.median(),
            earliest=t['first'].min(),latest=t['last'].max()))
    return out

def run(glia,ind,work,out):
    p=prepare(glia,ind)
    summarize(out,p)
    print('reference ready',flush=True)
    original=joined(HERE/'results','blocks').set_index(['run','block'])
    evidence=joined(HERE/'results','evidence').set_index(['run','block','gene']).sort_index()
    todo=check_runs()
    total=[];counts=[];seen=[];pairs=[];cache=[]
    for key,rec in todo.items():
        s,old,broad,locus=scan(key,rec,work,original,p)
        cache.append(s)
        for h in [1,2,3]:
            t=evidence.loc[key,h]
            assert len(t)==len(GENES)
            k=0
            for g,r in t.iterrows():
                for col in ['any_pair','strong_pair','both_mates','read_1','read_2','forward','reverse','mixed']:
                    assert old[h,g][col]==r[col],(key,h,g,col)
                    k+=1
            seen.append(dict(run=key,gsm=rec['gsm'],block=h,matches_checked=k,ok=True))
        for g in NAMES:
            t=broad[g]
            counts.append(dict(gsm=rec['gsm'],gene=g,**{k:t[k] for k in ['any_pair','strong_pair','both_mates','forward','reverse',
                   'mixed','strong_forward','strong_reverse','both_forward','both_reverse']}))
        pairs.extend(locus)
        print(key,len(locus),flush=True)
    seq=pd.concat(cache,ignore_index=True)
    assert seq.words_sha256.nunique()==1 and seq.reads_sha256.nunique()==126
    save(out,'strand_selection',seq)
    save(out,'strand_original_check',seen)
    save(out,'strand_gene_counts',counts)
    df=pd.DataFrame(pairs)
    g=df[df.policy=='gene']
    assert len(g)==328 and g.strong.sum()==223 and g.both.sum()==182
    assert g.any_coding_only.sum()==318 and g.any_other_only.sum()==10
    assert g.orientation.eq('opposite').sum()==149
    for tag,cols in [('by_region',['region']),('by_feature',['region','feature']),
                     ('by_sample',['gsm']),('by_series',['series','region']),('by_exon',['region','ref_exons'])]:
        save(out,'strand_'+tag,collapse(df,['policy','orientation']+cols))
    bins=[]
    for notion,t in df.groupby(['policy','orientation'],sort=True):
        for lab,v in [('left',t['first']),('right',t['last'])]:
            for position,w in t.groupby((v-1)//100*100+1,sort=True):
                bins.append(dict(policy=notion[0],orientation=notion[1],edge=lab,bin_start=position,bin_end=position+99,
                     pairs=len(w),distinct=w.fragment.nunique(),strong=w.strong.sum(),both=w.both.sum(),libraries=w.gsm.nunique()))
    save(out,'strand_bins',bins)

if __name__=='__main__':run(*sys.argv[1:])
