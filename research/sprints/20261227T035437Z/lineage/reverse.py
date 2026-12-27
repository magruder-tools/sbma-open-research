"""Reference-first sensitivity check on the same prefixes. See reverse-plan.md."""
from pathlib import Path
from collections import defaultdict,Counter
import sys
from compare import base_data,qualified,scores,votes,write,table,W

def run(folder,work,out):
    groups=defaultdict(list)
    for r in table(folder/'inputs.tsv'):
        if r['group']!='reference':groups[r['group']].append(r['run_or_reference'])
    ids=sum(groups.values(),[])
    assert len(ids)==31 and set(groups['W'])==W
    assert set(groups['MN1'])=={'SRR6829626','SRR6829632'}
    data,depth=base_data(work,ids)
    panel=table(work/'panel.tsv')
    checks=table(work/'specific.tsv')
    assert len(checks)==len(panel)
    indices=[i for i,x in enumerate(panel) for base in range(4) if (1<<base)&int(x['altmask'])]
    assert len(indices)==len(data)
    for i,s in zip(indices,data,strict=True):
        assert s['gene']==panel[i]['gene'] and int(checks[i]['index'])==i
        s['index']=i
        s['exact']=int(checks[i]['unique_exact'])
        s['strict']=int(checks[i]['strict_no_catalog'])
    trace=[]
    def add(title,d):
        trace.append(dict(stage=title,alleles=len(d),sites=len(set(s['index'] for s in d)),
                          genes=len(set(s['gene'] for s in d)),transversion_genes=len(set(s['gene'] for s in d if s['tv']))))
        return d
    add('recurrent_reference',data)
    d=add('multi_offset',[s for s in data if qualified(s,groups['MN1'],3,True,0)])
    d=add('one_fifth',[s for s in d if qualified(s,groups['MN1'],3,True,.2)])
    add('exact_unique',[s for s in d if s['exact']])
    add('strict_unique_no_catalog',[s for s in d if s['strict']])
    write(out,'reverse_flow',trace)
    print(trace)
    rows=[];summary=[]
    for test in ['strict','transcript','exact']:
        z=d if test=='transcript' else [s for s in d if s[test]]
        for subset in ['all','transversions']:
            p=z if subset=='all' else [s for s in z if s['tv']]
            for threshold in [3,2,1]:
                def covered(s,g):return votes(s,groups[g])[1]>=threshold
                c=['W','NSC34','N2a']
                for extra in ['','MN1_secondary','A/J','C57BL/6J','D','T']:
                    required=c+([extra] if extra else [])
                    sub=[s for s in p if all(covered(s,g) for g in required)]
                    info=dict(filter=test,subset=subset,min_bases=threshold,also=extra or 'none',
                          eligible_sites=len(p),sites=len(sub),genes=len(set(s['gene'] for s in sub)))
                    value={}
                    for g in ['MN1']+required:
                        v=scores(sub,groups[g])
                        rows.append({**info,'group':g,
                            'individually_covered_genes':len(set(s['gene'] for s in p if covered(s,g))),**{
                                'bases':v['bases'],'matching':v['matching'],'mean_site':v['equal_site'],
                                'mean_gene':v['equal_gene']}})
                        value[g]=v['equal_gene']
                    q=dict(info,W=value['W'],N2a=value['N2a'],NSC34=value['NSC34'],
                           extra=value.get(extra,''),above_N2a=value['W']-value['N2a'] if sub else '',
                           above_NSC34=value['W']-value['NSC34'] if sub else '')
                    summary.append(q)
                    if not extra and threshold==3:print(q)
    write(out,'reverse_sources',rows)
    write(out,'reverse_summary',summary)

if __name__=='__main__':
    if not __debug__:raise ValueError('Keep assertions enabled')
    run(*map(Path,sys.argv[1:4]))
