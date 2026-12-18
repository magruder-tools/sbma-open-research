"""P60i, P63q and P65a. Count data-supported paths in mouse long-read annotations.
A local junction combination is not a full transcript or evidence for protein.
"""
from atlas import series,AGE,GENES
from collections import Counter,defaultdict
from pathlib import Path
import sys
import pandas as pd


def junctions(e):
    return {(x[1],y[0]) for x,y in zip(e,e[1:])}


def classify(g,chrom,strand,ex):
    assert ex==sorted(ex)
    edges=junctions(ex)
    selected=set()
    if g=='Uchl1':
        assert (chrom,strand)==('chr5','+')
        if (66676331,66676944) in edges:selected.add('plusNine')
        if (66676799,66676944) in edges:selected.add('lateFirst')
        if (66676322,66676436) in edges:selected.add('firstJoin')
        if (66676447,66676944) in edges:selected.add('secondJoin')
        if {'firstJoin','secondJoin'}<=selected:selected.add('both')
        if any(a<=66676290<=b for a,b in ex):selected.add('includesStart')
    elif g=='Eda':
        assert (chrom,strand)==('chrX','+')
        entry={(100392384,100395019):'earlier',(100392384,100395028):'later'}
        leave={(100395143,100396905):'short',(100395149,100396905):'long',
               (100395143,100395675):'internal',(100395107,100396905):'shorter'}
        for k,v in {**entry,**leave}.items():
            if k in edges:selected.add(v)
        for a in entry.values():
            for b in leave.values():
                if {a,b}<=selected:selected.add(a+'_'+b)
        if any(a<=99975781<=b for a,b in ex):selected.add('includesStart')
        if (99976176,100309994) in edges:selected.add('refFirst')
        if {'includesStart','earlier_short'}<=selected:selected.add('earlyShortWithStart')
        if {'earlier_short','later_short','earlier_long','later_long'}&selected:selected.add('bothDirect')
    elif g=='Pln':
        assert (chrom,strand)==('chr10','+')
        if any(a<=53343864 and b>=53344022 for a,b in ex):selected.add('codingSpan')
        if not any(a<=53344022 and b>=53343864 for a,b in ex):selected.add('noCodingOverlap')
        if (53337795,53343757) in edges:selected.add('firstJoin')
        if (53342108,53343757) in edges:selected.add('alternativeJoin')
        if sum(b-a+1 for a,b in ex)<159:selected.add('shorterThanCDS')
    return selected


def summary(d,out):
    out.mkdir(exist_ok=True,parents=True)
    groups=defaultdict(Counter)
    totals=Counter()
    loc=[]
    for r,x in series(d):
        lib=defaultdict(Counter)
        age=r['age']
        for g,t,n,category,subtype,length,width,chrom,strand,ex in x['rows']:
            assert width==length
            lib[g]['total']+=n
            lib[g]['mono' if len(ex)==1 else 'multi']+=n
            lib[g]['class_'+category]+=n
            for tag in classify(g,chrom,strand,ex):
                lib[g][tag]+=n
            if g in ['Uchl1','Eda','Pln']:
                key=(g,category,len(ex),length,tuple((a,b) for a,b in ex))
                totals[key,'count']+=n
                totals[key,'nmodels']+=1
        for a in [age,'pool']:
            for g in GENES:
                groups[a,g,'assigned'].update(lib[g])
                groups[a,g,'detected'].update(k for k,n in lib[g].items() if n>0)
                groups[a,g,'assigned']['libraryTotal']+=x['total']
                groups[a,g,'detected']['libraryTotal']+=1
    rows=[]
    for g in GENES:
        for feat in sorted(groups['pool',g,'assigned']):
            for a in AGE+['pool']:
                rows.append([g,feat,a,groups[a,g,'assigned'][feat],groups[a,g,'detected'][feat]])
    result=pd.DataFrame(rows,columns='gene feature age counts libraries'.split())
    result.to_csv(out/'assignments.csv',index=False)
    for (key,kind),count in totals.items():
        if kind!='count':continue
        g,cat,n,length,es=key
        loc.append([g,cat,n,length,count,totals[key,'nmodels'],' '.join(f'{a}-{b}' for a,b in es)])
    pd.DataFrame(sorted(loc),columns='gene category exons length counts models intervals'.split()).to_csv(out/'intervals.csv',index=False)
    for g in ['Eda','Uchl1','Pln']:
        print(g,'pooled counts',groups['pool',g,'assigned'])
        print(g,'positive libraries',groups['pool',g,'detected'])


if __name__=='__main__':summary(*map(Path,sys.argv[1:3]))
