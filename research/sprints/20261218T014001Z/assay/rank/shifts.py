"""R02. How different would detection limits have to be? Group arithmetic only."""
from pathlib import Path
import sys,hashlib,math,itertools
from fractions import Fraction
from math import sqrt
import numpy as np
import openpyxl
from exact import save
sys.dont_write_bytecode=True
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import analyze as p
Q=10000


def pava(v,exact=False):
    # Monotone projection of coefficients. We never fit participant values.
    blocks=[]
    for x in v:
        a,b=x,1
        while blocks and a*blocks[-1][1]<b*blocks[-1][0]:
            c,d=blocks.pop()
            a+=c
            b+=d
        blocks.append((a,b))
    if not exact:return sum(a*a/b for a,b in blocks)
    fit=[Fraction(a,b) for a,b in blocks for _ in range(b)]
    # Certificate: nondecreasing, difference v - fit has nonnegative
    # prefix sums and total 0, hence nonpositive product with every
    # nondecreasing vector of measurements.
    residual=list(itertools.accumulate(x-y for x,y in zip(v,fit)))
    assert sorted(fit)==fit and min(residual)>=0 and residual[-1]==0
    return sum(x*x for x in fit)


def ordering(h):
    ctl=[int(k+i) for i,k in enumerate(h[::-1])]
    case=[i for i in range(30) if i not in ctl]
    assert len(case)==len(ctl)==15
    assert sum(i<j for i in case for j in ctl)==sum(h)
    return case,ctl


def ranks(case,ctl,total,goal):
    # Compare with the highest 'goal' cases and highest (total-goal) controls.
    nc=total-goal
    low_ctl=15-nc
    detected=sorted(case[15-goal:]+ctl[low_ctl:])
    preferred=sum(k>=30-total for k in case)
    flips=[sum((i>=l)!=(i in detected) for i in range(30)) for l in range(31)]
    fixed=flips[30-total]
    assert fixed==2*abs(preferred-goal)
    inversions=sum(i<j for i in detected for j in range(30) if j not in detected)
    assert inversions==sum(i+30-total-v for i,v in enumerate(detected))
    cross=sum(i<j for i in case[15-goal:] for j in ctl[:low_ctl])
    assert cross==inversions
    return dict(fixed_case_count=preferred,fixed_changes=fixed,best_any_count_changes=min(flips),
                flag_inversions=inversions,area_only_min_inversions=max(0,goal*low_ctl-
                     sum(i>j for i in case for j in ctl)))


def check(case,ctl,total,goal,gap,se,mult):
    a=int(goal)
    b=15-int(total)+a
    if b<=0 or case[-a]>=ctl[b-1]:
        return dict(multiplier=mult,moment_lower=0.,order_lower=0.,lambda_numerator=0,
                    projection_squared=0.,denominator=Q)
    s0=210*(se*mult+1e-12)**2
    R=sqrt(s0+7.5*(gap+1e-12)**2)
    base=max(0.,gap-sqrt(s0*(1/a+1/b-2/15))-1e-10)
    where=(case[-a],ctl[b-1])
    start=[-Q if k in case else Q for k in range(30)]
    def vector(t):
        v=start.copy()
        v[where[0]]+=t
        v[where[1]]-=t
        return v
    def candidate(t):
        return (15*Q*(gap-1e-12)-R*sqrt(pava(vector(t))))/t
    # The inequality holds at every multiplier, so optimizing is optional.
    ids=sorted(set(int(x) for x in np.geomspace(.001*Q,100*Q,144)))
    idx=max(range(len(ids)),key=lambda i:candidate(ids[i]))
    lo=ids[max(0,idx-1)]
    hi=ids[min(len(ids)-1,idx+1)]
    while hi-lo>7:
        left=lo+(hi-lo)//3
        right=hi-(hi-lo)//3
        if candidate(left)<candidate(right):lo=left
        else:hi=right
    t=max(range(lo,hi+1),key=candidate)
    projection=pava(vector(t),True)
    ans=max(0.,(15*Q*(gap-1e-12)-R*sqrt(float(projection)))/t-1e-10)
    return dict(multiplier=mult,moment_lower=base,order_lower=ans,lambda_numerator=t,
                projection_squared=str(projection),denominator=Q)


def main(book,pdf):
    for file,sha in [(book,p.XLSX),(pdf,p.PDF)]:
        assert hashlib.sha256(Path(file).read_bytes()).hexdigest()==sha
    table=openpyxl.load_workbook(book,data_only=True,read_only=True)['Fig2 B.D+Fig3']
    _,blue,rect=p.read_figure(pdf)
    H=p.heights(blue,rect,15,15,p.NIH)[0]
    assert np.array_equal(H,p.heights(blue,rect,15,15,p.NIH,4)[0])
    flags=[]
    limits=[]
    for name,row in [('RGMA',65),('ART3',27),('MSTN',86)]:
        marker,site,delta,se,_,_,_,fraction=next(table.iter_rows(min_row=row,max_row=row,values_only=True))[:8]
        assert marker==name and site=='NIH' and delta<0
        total=round(30*fraction/100)
        h=H[p.PROTEINS.index(name)]
        other=np.array([sum(h>=j) for j in range(1,16)])
        for label,hs in [('primary',h),('swapped',other)]:
            case,ctl=ordering(hs)
            # Even unperturbed coefficients must be compatible with the
            # norm and group separation if the ordering has been read correctly.
            g=[-1 if i in case else 1 for i in range(30)]
            assert 15*abs(delta)<sqrt(float(pava(g,True))*(210*se*se+7.5*delta*delta))
            count=sum(i>=30-total for i in case)
            for goal in range(count,16):
                x=dict(marker=name,row=row,axes=label,above_total=total,above_cases=goal)
                flag=ranks(case,ctl,total,goal)
                flags.append(dict(**x,**flag))
                for m in [1.,1.05,1.10,1.25,1.5,2.]:
                    bound=check(case,ctl,total,goal,-delta,se,m)
                    if goal in (6,7,8) and m==1.:
                        print(name,label,goal,flag['fixed_changes'],flag['best_any_count_changes'],
                              flag['flag_inversions'],round(bound['moment_lower'],5),round(bound['order_lower'],5))
                    limits.append(dict(**x,**bound))
    save('flags.csv',flags)
    save('limits.csv',limits)


if __name__=='__main__':
    main(*sys.argv[1:3])
