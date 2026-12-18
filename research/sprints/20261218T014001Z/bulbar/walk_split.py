#!/usr/bin/env python3
"""W11i | Doreswamy S1, supplemental workbook, only grouped output.
Python 3.10+ and openpyxl. Usage: python3 -B walk_split.py [path_to_supplement.xlsx]
"""
from hashlib import sha256
from io import BytesIO
from itertools import combinations
from math import sqrt
from pathlib import Path
from statistics import correlation, mean, stdev
from collections import Counter
from sys import argv
from urllib.request import urlopen
from openpyxl import load_workbook

URL='https://journals.plos.org/digitalhealth/article/file?type=supplementary&id=info:doi/10.1371/journal.pdig.0001416.s001'
SHA256='47908daaac14c9ce687d44efbbfdeb5c2dda9d077beb8420fdbfe3ef1ebde1ee'


def read():
    data=Path(argv[1]).read_bytes() if len(argv)>1 else urlopen(URL,timeout=40).read()
    assert sha256(data).hexdigest()==SHA256, 'Workbook has changed. Recheck headers and version.'
    sheet=load_workbook(BytesIO(data),read_only=True,data_only=True)['Sheet1']
    assert sheet['F1'].value=='SBMAFRS' and sheet['G1'].value=='Walking (SBMAFRS) (0-4)'
    pairs={}
    for key,t,*cols in sheet.iter_rows(min_row=2,max_col=7,values_only=True):
        assert t in (1,2,3) and t not in pairs.setdefault(key,{})
        a,b=cols[-2:]
        assert all(isinstance(v,(int,float)) for v in (a,b))
        assert 0<=b<=4 and 0<=a-b<=52
        pairs[key][t]=(b,a-b)
    assert len(pairs)==10 and all(len(row)==3 for row in pairs.values())
    return list(pairs.values())


def rank_values(v):
    return [sum(a<x for a in v)+(1+v.count(x))/2 for x in v]


def exact(x,y):
    # Uniformly re-align one column, holding the two marginals fixed.
    # Compare absolute centered cross products without floating rounding.
    c=Counter(x)
    N=len(y)
    target=abs(N*sum(i*j for i,j in zip(x,y))-sum(x)*sum(y))
    def count(i,z):
        if i==N:
            return (int(abs(N*z-sum(x)*sum(y))>=target),1)
        hits=total=0
        for a in c:
            if c[a]:
                c[a]-=1
                h,n=count(i+1,z+a*y[i])
                hits+=h
                total+=n
                c[a]+=1
        return hits,total
    hits,total=count(0,0)
    return hits/total


def describe(rows,visit,report=False):
    x,y=zip(*(d[1] for d in rows))
    a,b=zip(*(d[visit] for d in rows))
    u=[i-j for i,j in zip(a,x)]
    v=[i-j for i,j in zip(b,y)]
    if report:
        print('  Constant change for walking and other items respectively',not stdev(u),not stdev(v))
        if visit==3:
            assert all(float(i).is_integer() for i in x+y+tuple(u+v))
            for name,p,q in [('baseline',x,y),('change',u,v)]:
                print(f'  {name} Spearman {correlation(rank_values(p),rank_values(q)):.6f}'
                      f' | exact two-sided Pearson re-pairing probability {exact(p,q):.6f}')
    return correlation(x,y),correlation(u,v) if stdev(u)*stdev(v)>0 else None


def main():
    rows=read()
    matching=[]
    sensitivity=[]
    for subset in combinations(rows,8):
        t=[sum(d[3]) for d in subset]
        base,change=describe(subset,3)
        sensitivity.append((base,change))
        if abs(mean(t)-38.5)<.05 and abs(stdev(t)/sqrt(8)-3.37)<.005:
            matching.append(subset)
    assert len(matching)==1
    for title,group in [('all workbook',rows),('published summaries compatible',matching[0])]:
        for t in [2,3]:
            print(f'{title} n={len(group)} | month {6*(t-1)}')
            base,change=describe(group,t,True)
            value='undefined' if change is None else f'{change:.6f}'
            print(f'  r baseline {base:.6f} | r change {value}')
    defined=[(b,c) for b,c in sensitivity if c is not None]
    print('Subsets of 8 with defined change correlation',len(defined),'of',len(sensitivity))
    print('Lower than baseline',sum(c<b for b,c in defined),'| below 0.15',sum(c<.15 for b,c in defined))
    print(f'Range {min(c for b,c in defined):.6f} to {max(c for b,c in defined):.6f}')


if __name__=='__main__':
    main()
