"""R03. Necessary tests on published summary statistics only.
Use the original workbook and retain the sibling age, partial and traits folders.
"""
import sys, math, itertools, csv
from fractions import Fraction
from pathlib import Path
import numpy as np
sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"age"))
from clinical import get_items
ROOT = Path(__file__).resolve().parent
HALF = math.pi/2
ALL = [(0., HALF)]
KEEP = Fraction(17*30679, 16*32948)
ANGLE = math.acos(math.sqrt(KEEP))


def data(path):
    (a,dae),(b,dbe)=get_items(path)
    assert set(a.index)==set(b.index) and len(a)==14
    assert dae.max()+dbe.max()<2.1e-8
    return a.sort_index().to_numpy(),b.sort_index().to_numpy()


def pairs():
    # Only aggregate states. No participant records are inputs or outputs.
    states={(0,0)}
    for _ in range(16):
        states={(s+i,t+i*i) for s,t in states for i in range(5)}
    return {(16*t-s*s,17*(t+i*i)-(s+i)**2) for s,t in states
            if 16*t>s*s for i in range(5)}


def ratios():
    fracs=sorted({Fraction(17*d,16*f) for d,f in pairs()})
    assert fracs[-1]==1 and fracs[0]>0
    assert len(fracs)==1253
    return np.array(list(map(float,fracs)))


def merge(intervals):
    ls=[]
    for a,b in sorted(intervals):
        if not ls or a>ls[-1][1]:
            ls.append([a,b])
        else: ls[-1][1]=max(ls[-1][1],b)
    return ls


def windows(u,v,q2,tol):
    # u = v q cos(theta) +/- sqrt(1-q^2) sin(theta), within tol.
    # The two uncertainties add at most da+db since q cos(theta) <= 1.
    k=np.sqrt(q2)*v
    j=np.sqrt(1-q2)
    radius=np.hypot(k,j)
    assert radius.min()>1e-6
    lo=(u-tol-1e-12)/radius
    hi=(u+tol+1e-12)/radius
    use=(lo<=1)&(hi>=-1)
    maxdiff=np.arccos(lo[use].clip(-1,1))
    mindiff=np.arccos(hi[use].clip(-1,1))
    phase=np.arctan2(j[use],k[use])
    pieces=[]
    for sign in [1,-1]:
        p=sign*phase
        for start,end in [(p+mindiff,p+maxdiff),(p-maxdiff,p-mindiff)]:
            # Before shifting all endpoints are in [-2 pi,2 pi].
            for shift in [0,2*math.pi,-2*math.pi]:
                left=np.maximum(start+shift-5e-12,0.)
                right=np.minimum(end+shift+5e-12,HALF)
                ok=left<=right
                if ok.any():pieces.extend(zip(left[ok].tolist(),right[ok].tolist()))
    return merge(pieces)


def intersect(A,B):
    i=0
    j=0
    out=[]
    while i<len(A) and j<len(B):
        a,b=A[i]
        c,d=B[j]
        if a<=d and c<=b:out.append((max(a,c),min(b,d)))
        if b<=d:i+=1
        else:j+=1
    return out


def common(rows):
    z=ALL
    for r in sorted(rows,key=len):
        z=intersect(z,r)
        if not z:break
    return z


def contains(x,sets):
    return any(a<=x<=b for a,b in sets)


def min_gap(u,v,q2,keep):
    return np.min(np.abs(np.abs(u-v*np.sqrt(q2*keep))-np.sqrt((1-q2)*(1-keep))))


def nperm(mat):
    # Exact permanent of a 0/1 matrix, using bitsets of columns.
    counts={0:1}
    for row in sorted(mat,key=sum):
        n={}
        for i,edge in enumerate(row):
            if not edge:continue
            bit=1<<i
            for key,count in counts.items():
                if not key&bit:n[key+bit]=n.get(key+bit,0)+count
        counts=n
        if not n:return 0
    return sum(counts.values())


def summary(u,v,q2,tol,sign):
    a=[windows(x,sign*y,q2,tol) for x,y in zip(u,v)]
    z=common(a)
    omitted=[common(a[:k]+a[k+1:]) for k in range(len(a))]
    subsets=[common(a[:7]),common(a[7:]),common(a[::2]),common(a[1::2])]
    gaps=np.array([[min_gap(x,y*sign,q2,float(KEEP)) for y in v] for x in u])
    assert np.all((np.diag(gaps)<=tol+1e-12)==[contains(ANGLE,row) for row in a])
    return dict(tolerance=tol,orientation=sign,ranges=len(z),
                retention_low=min((math.cos(h)**2 for l,h in z),default=None),
                retention_high=max((math.cos(l)**2 for l,h in z),default=None),
                ranges_with_forecast=int(contains(ANGLE,z)),
                drop_one_nonempty=sum(bool(r) for r in omitted),
                drop_one_unique=sum(len(r)==1 for r in omitted),
                drop_one_contains_forecast=sum(contains(ANGLE,r) for r in omitted),
                half_ranges=' '.join(str(len(r)) for r in subsets),
                half_contains_forecast=sum(contains(ANGLE,r) for r in subsets),
                max_distance_at_forecast=np.diag(gaps).max(),
                valid_pairs_at_forecast=(gaps<=tol+1e-12).sum(),
                permutations_at_forecast=nperm(gaps<=tol+1e-12))


def save(rows,path):
    with open(path,"w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def main(path):
    u,v=data(path)
    q2=ratios()
    rows=[summary(u,v,q2,tol,s) for tol in [2.1e-8,1e-7,1e-6,1e-5,1e-4] for s in [1,-1]]
    save(rows,ROOT/"retention.csv")
    for r in rows:
        print(*r.values())
    # Even with all item signs chosen favorably, the total-score
    # norm cannot exceed this sum of projections if H is that total.
    for vals,n in [(u,17),(v,16)]:
        print(n,'upper root D for H = item sum',2*n*(np.abs(vals).sum()+14*2.1e-8))


if __name__=='__main__':
    main(sys.argv[1])
