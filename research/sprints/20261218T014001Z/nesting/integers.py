"""R03d. Integer numerator consistency, not a joint feasibility proof."""
import sys,math
import numpy as np
from test import data,pairs,save,ROOT,KEEP
TOL=2e-8
CAP=7000000


def family(n):
    # Check against the earlier enumeration, not an assumption of integrality in test.py
    import csv
    with (ROOT.parent/'age/results/integer_candidates.csv').open() as f:
        cand=sorted(int(r['D']) for r in csv.DictReader(f) if int(r['n'])==n)
    roots=([16474,32948] if n==17 else [30679])
    assert cand==sorted(base*m*m for base in roots for m in range(1,math.isqrt(CAP//base)+1))
    return cand


def sq(x):
    return x>=0 and math.isqrt(x)**2==x


def agreements(u,v,H17,H16,X17,X16):
    dz=16*H17-17*H16
    assert sq(dz)
    nz=np.sqrt(H17*X17)
    mz=np.sqrt(H16*X16)
    disc=16*X17-17*X16
    assert (np.rint(np.sqrt(disc))**2==disc).all()
    assert max(nz.max(),mz.max())*TOL<0.5
    count=0
    for x,y in zip(u,v):
        a=np.rint(nz*x).astype(np.int64)
        b=np.rint(mz*y).astype(np.int64)
        ok=(abs(x-a/nz)<=TOL+1e-14)&(abs(y-b/mz)<=TOL+1e-14)
        ok&=(16*a-17*b)**2==dz*disc
        count+=int(ok.any())
    return count


def main(path):
    u,v=data(path)
    X16,X17=np.array(sorted(pairs()),dtype=np.int64).T
    rows=[]
    for n in family(17):
        for m in family(16):
            dz=16*n-17*m
            if not sq(dz):continue
            pos=agreements(u,v,n,m,X17,X16)
            neg=agreements(u,-v,n,m,X17,X16)
            rows.append(dict(D17=n,D16=m,forecast_ratio=int(16*n*KEEP==17*m),
                    agreed_items=pos,opposite_orientation=neg))
    print('tested pairs',len(family(17))*len(family(16)),'square',len(rows))
    print('fits',sum(r['agreed_items']==14 for r in rows),
          'opposite',sum(r['opposite_orientation']==14 for r in rows))
    for z,n in [(u,17),(v,16)]:
        limit=2*n*(abs(z).sum()+14*TOL)
        print('total score limit',n,limit,'minimum sqrt D',math.sqrt(min(family(n))))
    save(rows,ROOT/'integer_pairs.csv')


if __name__=="__main__":
    main(sys.argv[1])
