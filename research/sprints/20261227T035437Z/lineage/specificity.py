"""Apply post hoc genome and catalog checks to the frozen mouse RNA comparison.
No changes to the original discovery or its primary coverage threshold.
"""
from pathlib import Path
import sys
from collections import defaultdict
from statistics import mean
from compare import base_data,choose,write,votes,scores,table,LINES,W

def run(folder,work,out):
    groups=defaultdict(list)
    for row in table(folder/'inputs.tsv'):
        if row['group']!='reference':groups[row['group']].append(row['run_or_reference'])
    assert set(groups['W'])==W and len(groups['MN1'])==2
    data,depth=base_data(work,sum(groups.values(),[]))
    panel=table(work/'panel.tsv')
    specific=table(work/'specific.tsv')
    assert len(panel)==len(data)==len(specific)==91
    for j,(p,s,row) in enumerate(zip(panel,specific,data,strict=True)):
        assert int(p['altmask']).bit_count()==1 and int(s['index'])==j
        assert p['gene']==row['gene']
        row.update({key:int(v) for key,v in s.items()})
    used,_=choose(data)
    checks=[('all',lambda x:True)]+[(k,lambda v,k=k:v[k]) for k in
                    ['unique_exact','unique_strict','strict_no_catalog']]
    rows=[]
    per=[]
    for gname,comp in [('two_controls',groups['MN1']),
                        ('four_other_conditions',groups['MN1_secondary']),
                        ('pooled_six',groups['MN1']+groups['MN1_secondary'])]:
        q={'MN1':comp,'N2a':groups['N2a'],'NSC34':groups['NSC34']}
        for tag,check in checks:
            filtered=[s for s in used if check(s)]
            for dep in [1,2,3]:
                sub=[s for s in filtered if all(votes(s,g)[1]>=dep for g in q.values())]
                info=dict(reference=gname,filter=tag,min_bases=dep,retained=len(filtered),
                          sites=len(sub),genes=len(set(s['gene'] for s in sub)),
                          transversion_genes=len(set(s['gene'] for s in sub if s['tv'])))
                summary={g:scores(sub,ids)['equal_gene'] for g,ids in q.items()}
                info.update(summary)
                for label in ['N2a','NSC34']:
                    info['delta_'+label]=summary['MN1']-summary[label] if sub else ''
                rows.append(info)
                if gname=='two_controls' and dep==3 and tag=='all':
                    for s in sub:
                        r={k:s[k] for k in ['index','gene','chrom','tv','exact','within_one','unique_exact','unique_strict']}
                        for group in ['W']+LINES:
                            r[group+'_share_votes'],r[group+'_all_votes']=votes(s,groups[group])
                        per.append(r)
    write(out,'specificity',rows)
    write(out,'primary_sites',per)
    for r in per:print(r)
    for r in rows:
        if r['filter']=='strict_no_catalog':print(r['reference'],r['min_bases'],r['retained'],r['genes'],r['delta_N2a'],r['delta_NSC34'])

if __name__=='__main__':
    if not __debug__:raise ValueError('Keep assertions enabled')
    run(*map(Path,sys.argv[1:4]))
