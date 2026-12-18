"""R09. How strong could an inverse Pearson correlation be after tying low readings?
Aggregate restrictions only. Known outcome values need no pairing to protein readings.
"""
import sys,csv,hashlib,itertools,math
from pathlib import Path
from math import sqrt,asin,acos,cos
import numpy as np
from scipy.stats import t
ROOT=Path(__file__).resolve().parent
sys.dont_write_bytecode=True
sys.path.insert(0,str(ROOT.parents[1]/'liver'/'association'))
from imaging import read_pdf,marks,FILENAMES
A=.803445
N=14


def load(path):
    assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==FILENAMES[0]
    img=read_pdf(path,5,(2261,1612))
    z,n=marks(img,'B',5,125,'erosion')
    assert n==13
    # Use vertical units of pixels above zero. Positive scale cancels.
    return np.sort(z[:,1]+619.)


def ss(z):
    return float(np.sum((z-z.mean())**2))


def max_possible(y,m,k):
    # y contains sorted nonnegative outcome values, m additional unknowns.
    # The maximum negative correlation pairs larger protein readings with
    # smaller outcomes. At any fixed outcome distribution, the square of
    # the optimum is 1 minus the residual SS of the largest N-k over full SS.
    n=len(y)+m
    assert 0<k<=(n+1)//2 and m<n-k and (np.diff(y)>=0).all()
    best=0.
    for j in range(min(k,m)+1):
        # j unknowns among the lowest k. These may all be set to 0.
        # The remaining b unknowns above them may all be set to one value z.
        b=m-j
        h=y[k-j:]
        u=np.r_[y,np.zeros(j)]
        c,d=ss(h),ss(u)
        if not b:
            best=max(best,1-c/d)
            continue
        z0=float(y[k-j-1]) if k>j else 0.
        # Write high and total SS as C(z)=a z^2+b z+c, D(z)=e z^2+f z+g.
        # Stationary points solve C'D-CD'=0, a quadratic.
        aa=b*len(h)/(n-k)
        bb=-2*aa*h.mean()
        cc=c+aa*h.mean()**2
        ee=b*len(u)/n
        ff=-2*ee*u.mean()
        gg=d+ee*u.mean()**2
        candidates=[z0]
        for val in np.roots([aa*ff-bb*ee,2*(aa*gg-cc*ee),bb*gg-cc*ff]):
            if abs(val.imag)<1e-8 and val.real>=z0:
                candidates.append(float(val.real))
        for q in candidates:
            value=1-(c+aa*(q-h.mean())**2)/(d+ee*(q-u.mean())**2)
            best=max(best,value)
        best=max(best,1-aa/ee)
    return sqrt(max(0.,best))


def with_error(y,m,k,err,axis):
    r=max_possible(y,m,k)
    # Rotation of a centered outcome vector is at most asin(e / norm).
    # Error in zero position has one common sign for all observed marks.
    n=m+len(y)
    rad=math.sqrt(len(y))*err+math.sqrt(len(y)*m/n)*axis
    delta=asin(min(1,rad/sqrt(ss(y))))
    return r,cos(max(0,acos(r)-delta))


def census(y,k,m):
    assert len(y)==13
    results=[with_error(np.delete(y,inds),m,k,2,2)
        for inds in itertools.combinations(range(len(y)),m-1)]
    a,b=np.max(results,axis=0)
    # Could an exact duplicate on the plot count as a fourteenth observation?
    repeated=[with_error(np.sort(np.r_[y,v]),0,k,2,2) for v in y] if m==1 else []
    rep=max((r[1] for r in repeated),default=None)
    # If all low readings are made equal, a^2 versus b^2 alone does not give
    # a variance fraction. Bound the rotation between the two predictors.
    angle=max(0.,acos(min(1,b))-acos(A))
    return dict(shared=N-m,new=m,detected_at_most=k,subsets=len(results),
         max_magnitude=float(a),upper_at_two_pixels=float(b),
         hidden_duplicate_upper=rep,excludes_original_magnitude=bool(b<A),
         centered_variance_unexplained_at_least=math.sin(angle)**2,
         student_p_at_best_if_ordinary=2*t.sf(b*sqrt(12/(1-b*b)),12) if b<1 else 0.)


def save(rows,name):
    with open(ROOT/name,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0])
        w.writeheader()
        for row in rows:
            w.writerow({k:round(float(v),10) if isinstance(v,(float,np.floating)) else v for k,v in row.items()})


def main(path):
    y=load(path)
    rows=[]
    for m in range(1,5):
        for k in range(1,8):
            rec=census(y,k,m)
            rows.append(rec)
            print(*[round(v,6) if isinstance(v,float) else v for v in rec.values()],flush=True)
    save(rows,'subsets.csv')
    direct=[]
    for k in range(1,14):
        cv=sqrt((N/(N-1))*(k/(N-k)))/A
        direct.append(dict(detected=k,largest_sample_CV=cv))
    save(direct,'spread.csv')


if __name__=='__main__':
    main(sys.argv[1])
