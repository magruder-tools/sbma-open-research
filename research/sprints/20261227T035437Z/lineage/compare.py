"""Compute aggregate results. Uses only the new mouse QC panel and table counts.
python compare.py INPUT WORK OUTPUT
No participant data are involved. The primary rule is in forecast.md.
"""
from pathlib import Path
import sys,csv
from statistics import mean
from collections import defaultdict,Counter
from replay import table,W

DISC=['SRR17582220','SRR17582219']
CHECK=['SRR17582218','SRR17582229']
LINES=['MN1','N2a','NSC34']


def write(out,name,rows):
    assert rows
    with (out/(name+'.csv')).open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        for r in rows:w.writerow({k:(f'{v:.9g}' if type(v)==float else v) for k,v in r.items()})


def base_data(work,ids):
    panel=table(work/'panel.tsv')
    data={}
    for j,r in enumerate(panel):
        m=int(r['altmask'])
        for a in range(4):
            if m&(1<<a):
                ref=int(r['ref'])
                assert a!=ref
                data[j,a]=dict(gene=r['gene'],chrom=r['chr'],tv=(a^ref)!=2,reads={})
    nreads={}
    for acc in ids:
        f=table(work/(acc+'.tsv'))
        assert len(f)==len(data)
        n,={int(r['nread']) for r in f}
        nreads[acc]=n
        for raw in f:
            r={k:int(v) for k,v in raw.items()}
            s=data[r['index'],r['alt']]['reads']
            assert acc not in s
            s[acc]=r
            r['total']=r['ref']+r['other']+r['hits']
    return list(data.values()),nreads


def qualified(s,which,hit_floor,multi,frac):
    for name in which:
        r=s['reads'][name]
        if r['hits']<hit_floor or (multi and not r['multi_offset']) or r['hits']<frac*r['total']:
            return False
    return True


def choose(data):
    stages=[]
    options=[('common_reference_and_recurrent',[],0,False,0),
             ('multiple_offsets_in_discovery',DISC,3,True,0),
             ('fraction_in_discovery',DISC,3,True,.2),
             ('support_and_fraction_in_other_W',CHECK,2,False,.2)]
    for stage,libs,n,m,f in options:
        data=[s for s in data if qualified(s,libs,n,m,f)]
        stages.append(dict(stage=stage,sites=len(data),genes=len({s['gene'] for s in data}),
                           chromosomes=len({s['chrom'] for s in data}),
                           transversion_sites=sum(s['tv'] for s in data),
                           transversion_genes=len({s['gene'] for s in data if s['tv']})))
    return data,stages


def votes(s,libraries,inside=False):
    b=[s['reads'][x] for x in libraries]
    return (sum(r['inner' if inside else 'hits'] for r in b),
            sum(r['inner_all' if inside else 'total'] for r in b))


def scores(data,libs,inside=False):
    points=[]
    by_gene=defaultdict(list)
    for s in data:
        alt,n=votes(s,libs,inside)
        if n:
            points.append((alt,n))
            by_gene[s['gene']].append(alt/n)
    return dict(covered=len(points),genes=len(by_gene),
                bases=sum(p[1] for p in points),matching=sum(p[0] for p in points),
                equal_site=mean([a/n for a,n in points]) if points else '',
                equal_gene=mean(mean(x) for x in by_gene.values()) if points else '')


def compare(data,groups):
    per=[]
    pair=[]
    omit=[]
    def match(label,depth=3,panel=data,required=LINES,inside=False):
        sub=[s for s in panel if all(votes(s,groups[g],inside)[1]>=depth for g in required)]
        base=dict(rule=label,min_per_group=depth,sites=len(sub),
                  genes_common=len({s['gene'] for s in sub}),
                  chromosomes=len({s['chrom'] for s in sub}))
        b={}
        for group in ['W']+LINES+[q for q in required if q not in LINES]:
            b[group]=scores(sub,groups[group],inside)
            per.append({**base,'group':group,**b[group]})
        if label in ('primary','transversion'):
            for g in LINES+['W']:
                for acc in groups[g]:
                    per.append({**base,'group':acc,**scores(sub,[acc],inside)})
        for q in ('N2a','NSC34'):
            if sub:
                ab=lambda s,name:votes(s,groups[name],inside)
                def gap(s):
                    x,y=ab(s,'MN1')
                    z,w=ab(s,q)
                    return x/y-z/w
                grouped=defaultdict(list)
                for s in sub:grouped[s['gene']].append(gap(s))
                gaps=[mean(t) for t in grouped.values()]
                m=b['MN1']['equal_gene']-b[q]['equal_gene']
                assert abs(m-mean(gaps))<1e-10
                pair.append({**base,'against':q,'delta':m,
                             'larger':sum(x>0 for x in gaps),'tied':gaps.count(0),
                             'smaller':sum(x<0 for x in gaps)})
                if label in ('primary','transversion'):
                    for col in ('gene','chrom'):
                        loo=[]
                        for item in set(s[col] for s in sub):
                            f=[s for s in sub if s[col]!=item]
                            if f:loo.append(scores(f,groups['MN1'])['equal_gene']-scores(f,groups[q])['equal_gene'])
                        if loo:omit.append({**base,'against':q,'omit':col,'min':min(loo),'max':max(loo)})
    match('primary')
    match('transversion',panel=[s for s in data if s['tv']])
    for n in (1,2,5,10):match('depth_'+str(n),n)
    match('interior',inside=True)
    match('with_AJ_quad',required=LINES+['A/J'])
    match('with_AJ_hippocampus',required=LINES+['hippo_A/J'])
    match('with_B6_quad',required=LINES+['C57BL/6J'])
    match('with_D_and_T',required=LINES+['D','T'])
    match('with_other_MN1',required=LINES+['MN1_secondary'])
    match('with_B6_neuron',required=LINES+['B6_neurons'])
    match('both_MN1_covered',panel=[s for s in data if all(votes(s,[i])[1] for i in groups['MN1'])])
    match('stricter_W',panel=[s for s in data if qualified(s,DISC+CHECK,3,True,.3)])
    return per,pair,omit


def run(folder,work,out):
    out.mkdir(exist_ok=True,parents=True)
    groups=defaultdict(list)
    inputs=table(folder/'inputs.tsv')
    for row in inputs:
        if row['group']!='reference':
            groups[row['group']].append(row['run_or_reference'])
    ids=sum(groups.values(),[])
    assert set(groups['W'])==W and len(groups['MN1'])==2 and len(ids)==31
    # Select on W only. Fixed W order and candidate IDs in all subsequent comparisons.
    raw,_=base_data(work,DISC+CHECK)
    selected,counts=choose(raw)
    write(out,'flow',counts)
    print(counts[-1])
    raw,nreads=base_data(work,ids)
    chosen,second=choose(raw)
    assert counts==second and len(chosen)==len(selected)
    rows=[]
    for name,libs in groups.items():
        for g,sub in [(name,libs)]+[(v,[v]) for v in libs]:
            rows.append(dict(group=name,source=g,reads=sum(nreads[x] for x in sub),**scores(chosen,sub)))
    write(out,'sources',rows)
    a,b,c=compare(chosen,groups)
    write(out,'comparisons',a)
    if b:write(out,'gaps',b)
    if c:write(out,'omissions',c)
    for item in b:
        if item['rule'] in ('primary','transversion'):print(item)


if __name__=='__main__':
    if not __debug__:raise ValueError('Keep assertions enabled')
    run(*map(Path,sys.argv[1:4]))
