"""Independent assay matching by name and direct worksheet XML. No visit-level data."""
from decimal import Decimal
from statistics import median
from pathlib import Path
import csv,sys,collections
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'context'))
from xmlcheck import raw


def name_only(sbma,hem):
    site=collections.defaultdict(dict)
    for row,(name,cohort,effect) in raw(sbma,2,3,'ABC'):
        site[name][cohort]=Decimal(effect)
    scores=[]
    for row,(name,score) in raw(hem,1,3,'DH'):
        if name and score and len(site[name])==2:
            n=site[name]['NIH']
            u=site[name]['UCL']
            scores.append((Decimal(score),name,n,u))
    # Discard names occurring more than once in the reference experiment.
    times=collections.Counter(k[1]for k in scores)
    selected=sorted([k for k in scores if times[k[1]]==1],reverse=True)[:100]
    return dict(matched=sum(x==1 for x in times.values()),n=len(selected),
        positive=sum(n>0 for _,_,n,u in selected),negative=sum(u<0 for _,_,n,u in selected),
        both=sum(n>0 and u<0 for _,_,n,u in selected),difference=sum(n>u for _,_,n,u in selected),
        NIH=median(n for _,_,n,u in selected),UCL=median(u for _,_,n,u in selected),
        delta=median(n-u for _,_,n,u in selected))


if __name__=='__main__':
    row=name_only(*sys.argv[1:3])
    print(row)
    with open(HERE/'check.csv','w',newline='')as f:
        w=csv.DictWriter(f,fieldnames=row)
        w.writeheader()
        w.writerow(row)
