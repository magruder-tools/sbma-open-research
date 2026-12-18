"""Alternate check via direct XML and unambiguous assay names. No pandas."""
from decimal import Decimal as D
from statistics import median
from pathlib import Path
import sys,collections,csv
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'counts'))
from independent import raw,read,pairs


def audit(sbma,sun):
    R=pairs(*read(sbma,sun))
    d={r['name']:r for r in R}
    assert len(d)==len(R)
    tags={'rs1354034':'A','rs6993770':'Z','rs342293':'7','rs342298':'7','rs342296':'7'}
    q=collections.defaultdict(set)
    count=collections.Counter()
    first={}
    for j,(prot,rs,p)in raw(sun,10,6,'IKO'):
        if rs not in tags or not prot:continue
        assert D(p)>D('10.76')
        count[rs]+=1
        if prot not in d:continue
        q[prot].add(tags[rs])
        first[prot,rs]=j
    assert count['rs1354034']==444 and count['rs6993770']==284
    rows=[]
    for g in ['A','Z','7','AZ','AZ7']:
        y=[r for r in R if q[r['name']]&set(g)]
        rows.append(dict(group=g,n=len(y),larger=sum(x['larger']for x in y),
            both=sum(x['both']for x in y),reverse=sum(x['reverse']for x in y),
            gap=median(x['gap']for x in y),
            other=sum(not x['sig_n']and not x['sig_u']for x in y),
            joint_sign_same=sum(x['sig_n']and x['sig_u']and x['same']for x in y),
            joint_sign_opposite=sum(x['sig_n']and x['sig_u']and not x['same']for x in y)))
    with open(HERE/'xmlproof.csv','w',newline='')as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print('matched rows in each published table',len(R))
    for r in R:
        if r['sig_n']and r['sig_u']and not r['same']:
            print(r['name'],*[first.get((r['name'],rs),'..')for rs in tags])
    print('all selected tags',rows[-1])


if __name__=='__main__':audit(*sys.argv[1:3])
