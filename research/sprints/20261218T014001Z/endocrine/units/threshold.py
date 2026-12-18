"""H05c,e. Hypothetical product units in H01, no individual output."""
import csv
import sys
from pathlib import Path
import numpy as np

here = Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent))
from community import dataset, windows, estimate, cluster_design, balance, logistic


def rows(path=None):
    data=dataset(path)
    _, q, target = windows(data)[0]
    design = cluster_design(data)
    kind, targets=balance(data,target)
    assert q.sum()==2168
    for value, rule in [(120,'>'),(138,'>'),(180,'>='),(200,'>')]:
        for mult in (1.,3.47):
            # Use the same base product throughout to isolate unit differences.
            threshold=value*mult
            above=data.ASI.gt(threshold) if rule=='>' else data.ASI.ge(threshold)
            stats={'T_unit':'nmol/L' if mult==1 else 'ng/mL','rule':rule,'number':value,
                   'SI_product':round(threshold,4),'mass_product':round(threshold/3.47,5)}
            if min((above&q).sum(),(~above&q).sum())<10:
                yield dict(**stats,share='sparse',low='',high='')
            else:
                r,_=estimate(data,design,data.w,above.astype(float),q,kind,targets)
                l,h=logistic(r)
                yield dict(**stats,share=round(r['mean'],7),low=round(l,7),high=round(h,7))


if __name__=='__main__':
    records=list(rows(sys.argv[1] if len(sys.argv)>1 else None))
    with open(here/'sensitivity.csv','w',newline='') as f:
        out=csv.DictWriter(f,fieldnames=list(records[0]))
        out.writeheader()
        out.writerows(records)
