"""Alternative checks for R01–02. Uses only public summaries and artificial ranks."""
import csv,sys,itertools,math,hashlib
from fractions import Fraction
from pathlib import Path
import numpy as np
from scipy.optimize import isotonic_regression
from scipy.stats import rankdata
import openpyxl
from shifts import p
from exact import ROOT,save


def rows(name):
    with open(ROOT/name,newline='') as f:return list(csv.DictReader(f))


def ties(n,k):
    # Directly enumerate all assignments for each nonconstant tied outcome.
    A=np.array(list(itertools.permutations(range(n),k)))
    pattern=np.arange(1,1<<(n-1))[:,None]
    outcomes=np.cumsum(np.column_stack((np.zeros(len(pattern)),(pattern>>np.arange(n-1))%2)),axis=1)
    y=(2*rankdata(outcomes,axis=1)-(n+1)).astype(int)
    x=rankdata([0]*(n-k)+list(range(1,k+1)))
    coef=np.round((2*x[-k:]-2*x[0])).astype(int)
    counts=[]
    for block in np.array_split(y,80):
        arr=abs(sum(block[:,idx]*b for idx,b in zip(A.T,coef)))
        counts.extend((arr==arr.max(axis=1)[:,None]).sum(axis=1))
    rec=rows('tie_patterns.csv')[k-1]
    assert min(counts)==int(rec['min_extreme_arrangements'])
    for m in [1,40,320]:
        key='patterns_permit_'+('nominal' if m==1 else str(m))
        assert sum(20*m*c<=len(A) for c in counts)==int(rec[key])
    return len(A)*len(counts)


def toy(m=4):
    # For *every* label order and detection vector in a small problem,
    # directly compute three costs. Minimize over the flag positions.
    n=2*m
    costs={}
    for b in itertools.product([0,1],repeat=n):
        ds=[sum(int(i>=t)!=flag for i,flag in enumerate(b)) for t in range(n+1)]
        inv=sum(b[i]>b[j] for i,j in itertools.combinations(range(n),2))
        costs[b]=(ds[n-sum(b)],min(ds),inv)
    checks=0
    for cases in itertools.combinations(range(n),m):
        controls=[j for j in range(n) if j not in cases]
        d={}
        for bits,cost in costs.items():
            a=sum(bits[i] for i in cases)
            b=sum(bits)-a
            d[a,b]=tuple(map(min,zip(cost,d.get((a,b),cost))))
        for (a,b),mins in d.items():
            flags=tuple(int(i in cases[m-a:] or i in controls[m-b:]) for i in range(n))
            assert costs[flags]==mins
            checks+=1
    return checks


def audit(book,pdf):
    for file,sha in [(book,p.XLSX),(pdf,p.PDF)]:
        assert hashlib.sha256(Path(file).read_bytes()).hexdigest()==sha
    table=list(openpyxl.load_workbook(book,data_only=True,read_only=True)['Fig2 B.D+Fig3'].values)
    _,blue,rect=p.read_figure(pdf)
    H=p.heights(blue,rect,15,15,p.NIH,4)[0]
    tested=compared=0
    errors=[]
    for r in rows('limits.csv'):
        row=table[int(r['row'])-1]
        heights=sorted(H[p.PROTEINS.index(r['marker'])])
        # Read one step at a time, reversing and relabeling for opposite axes.
        tags=[]
        for h in heights:
            tags.extend([-1]*(h-tags.count(-1)))
            tags.append(1)
        tags.extend([-1]*(30-len(tags)))
        if r['axes']=='swapped':tags=[-y for y in tags[::-1]]
        v=np.array(tags,dtype=float)
        a=int(r['above_cases'])
        b=15+a-int(r['above_total'])
        x=np.where(v==-1)[0][-a]
        y=np.where(v==1)[0][b-1]
        t=int(r['lambda_numerator'])/int(r['denominator'])
        gap=-row[2]
        within=210*(row[3]*float(r['multiplier']))**2
        base=max(0.,gap-math.sqrt(within*((1/a-1/15)+(1/b-1/15)))) if b>0 else 0.
        assert abs(base-float(r['moment_lower']))<1e-8
        tested+=1
        if not t:
            assert (b==0 or x>=y) and float(r['order_lower'])==0
            continue
        v[x]+=t
        v[y]-=t
        fit=isotonic_regression(v).x
        expect=float(Fraction(r['projection_squared']))/int(r['denominator'])**2
        assert abs(sum(fit**2)-expect)<1.e-8
        val=max(0.,(15*gap-math.sqrt(sum(fit**2)*(within+7.5*gap**2)))/t)
        errors.append(val-float(r['order_lower']))
        compared+=1
    assert min(errors)>-1.e-10 and max(errors)<1.e-7
    return tested,compared,max(errors)


if __name__=='__main__':
    tested,compared,diff=audit(*sys.argv[1:3])
    row=dict(tie_assignments=sum(ties(14,k) for k in [1,2,3]),toy_minima=toy(),
             scenarios=tested,projection_checks=compared,max_abs_diff=diff)
    print(row)
    save('verification.csv',[row])
