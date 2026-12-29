"""Distinguish a *predicted* sequence catalogue from quantified protein entries.
The denominators are table entries. Raw spectra and undistributed peptide hits are out of scope.
"""
from identity import *
import openpyxl

def rows(f,n):
    y=openpyxl.load_workbook(f,data_only=True,read_only=True)
    try:
        for i,r in enumerate(y.active.iter_rows(min_row=n,values_only=True),start=n):yield i,r
    finally:y.close()

def table(f):
    return [(str(a[0]),str(a[1]),str(a[2])) for i,a in rows(f,5) if a[0] is not None]
def base(s):
    return s.split('-')[0]
def components(s):
    v=re.fullmatch(r'MET([0-9]{3})(.+)',s)
    return (int(v[1]),v[2]) if v else (None,s)
def run(folder,out):
    f=data(folder,{'PMC13404309','PMC10267514','alternate'})
    x=entry(f)
    seed=x['P10275-1'][190:]
    sources={i:f[f'13059_2026_4120_MOESM{i}_ESM.xlsx'] for i in [1,2,3]}
    q={'GB2':table(sources[2]),'HeLa':table(sources[3])}
    regular={name:{base(k) for k,_,__ in seq if not k.startswith('MET')} for name,seq in q.items()}
    quantified={name:{k for k,_,__ in seq if k.startswith('MET')} for name,seq in q.items()}
    both=set.union(*quantified.values())
    seen=[];pred={};met2=[];similar=[];overlap=set()
    prefixes=[seed[:i] for i in digest(seed)[:3]]
    for i,r in rows(sources[1],3):
        k,desc,s=r[:3]
        if not k:continue
        n,accession=components(k)
        assert n is not None
        if k in pred:overlap.add(k)
        pred[k]=s
        hit=any(norm(w) in norm(s) for w in prefixes)
        if n==2:
            met2.append((k,base(accession),len(s),s))
        if base(accession)=='P10275' or hit:
            seen.append(dict(xlsx_row=i,candidate=k,parent=accession,ordinal=n,length=len(s),
                        exact_22=s==seed[:22],is_start_of_candidate=seed.startswith(s),
                        contains_reference_prefix=hit,in_GB2=k in quantified['GB2'],in_HeLa=k in quantified['HeLa']))
    assert not overlap
    write(out,'target_rows',seen)
    rows0=[];rates=[]
    for name in ['GB2','HeLa','either']:
        cells=list(q) if name=='either' else [name]
        capt=set.union(*(quantified[k] for k in cells))
        parents=set.union(*(regular[k] for k in cells))
        peptides={norm(pred[k]) for k in capt if k in pred}
        seqhits=[k for k in capt if k in pred and any(norm(w) in norm(pred[k]) for w in prefixes)]
        hits=[k for c in cells for k,desc,g in q[c] if 'P10275' in k or g=='AR' or re.search('androgen receptor$',desc,re.I)]
        rows0.append(dict(dataset=name,table_rows=sum(len(q[c]) for c in cells),distinct_predicted_ids=len(capt),
                       linked_to_S1=len(capt&set(pred)),distinct_non_MET_parent_accessions=len(parents),
                       parent_AR='P10275' in parents,any_AR=len(hits),candidate_prefix_in_MET=len(seqhits),
                       S1_rows=len(pred),S1_distinct_sequences=len(set(pred.values()))))
        for lab,crit in [('all_second',lambda n:True),('length22',lambda n:n==22),('length20to24',lambda n:20<=n<=24)]:
            for gate in [False,True]:
                group=[(k,g,s) for k,g,n,s in met2 if crit(n) and (not gate or g in parents)]
                strings={norm(s) for _,_,s in group}
                rates.append(dict(dataset=name,subset=lab,parent_required=gate,total=len(group),named=sum(k in capt for k,g,s in group),
                             distinct_strings_IL=len(strings),any_quantified_same_string_IL=len(strings&peptides)))
    write(out,'s1_screen',rows0);write(out,'background',rates)
    y=[]
    for n in [1,2]:
        count=labels=hits=near=0
        for i,r in rows(f[f'LSA-2023-01972_TableS{n}.xlsx'],3):
            if not any(s is not None for s in r):continue
            count+=1
            mark=[s for s in r if isinstance(s,str)]
            labels+=int(any('P10275' in s or s.strip()=='AR' or 'ANDR_HUMAN' in s for s in mark))
            if n==1:
                pep=r[4]
                hits+=int(any(norm(str(pep))==norm(w) for w in prefixes))
                near+=int(any(norm(str(pep))==norm(w[1:]) for w in prefixes))
        y.append(dict(table=n,n=count,AR_name_or_accession=labels,equal_prefix_IL=hits if n==1 else None,
                      equal_without_initiator_IL=near if n==1 else None))
    write(out,'cytosol',y)
    print(rows0,flush=True)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable checks')
    run(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else HERE/'results')
