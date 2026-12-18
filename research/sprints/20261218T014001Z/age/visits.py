"""P41. Repeated baseline ages and elapsed-time limits. Only aggregate moments."""
from math import sqrt
from pathlib import Path
import sys
sys.dont_write_bytecode=True
from clinical import V19, V12, W
import pandas as pd

PHI=(1+sqrt(5))/2
U=13.5/12
S=4.85/12


def case_required(e):
    # e is the half-width of the P32 regression rounding error in years.
    return (sqrt(W-(sqrt(V12)+sqrt(11)*e)**2)-sqrt(48)*e)**2


def from_case(A):
    # Invert the upper bound A <= (23 V19 + 34 V17)/19.
    return max(0,(19*A-23*V19)/34)


def projected(k,e):
    # k of 17 followed people have two visits after baseline.
    # T and B are upper bounds on the centered elapsed norm and its projection
    # on person-constant directions. The +2B sqrt(A) cross term alone uses B.
    r=sqrt(16+k)*S
    T=U*sqrt(17+4*k-(17+2*k)**2/(36+k))+PHI*r
    B=U*sqrt(.5*(17-k)+3*k-(17+2*k)**2/(36+k))+sqrt(5/3)*r
    return from_case((sqrt(case_required(e)-T*T+B*B)-B)**2)


def aggregate_bound(n,c,d,E,eps):
    # n are cell counts. c and d are the centered elapsed and projected
    # perturbation norm bounds. E holds mean-offset coefficients by group.
    q=U*sqrt(max(0,sum(i*v*v for i,v in zip(n,E))-
                         sum(i*v for i,v in zip(n,E))**2/19))+d
    return from_case(case_required(eps)-c*c-2*sqrt(V19)*q)


def direct(k,e,b):
    # Bound total age SS about the pooled baseline mean plus b times
    # the actual average follow-up interval. Center the cross term on the
    # 19-person space using the vanishing sum of baseline deviations.
    r=sqrt(16+k)*S
    T=U*sqrt(17+4*k-2*b*(17+2*k)+b*b*(36+k))+PHI*r
    return aggregate_bound([2,17-k,k],T,sqrt(5)*r,[-b,1-2*b,3-3*b],e)


def means(k,h,e,b,f):
    # Interval means by person and any allowed first interval
    # in [(1-f)m, (1+f)m] for those with two returns.
    # At the endpoints, h take the larger multiplier.
    a=17-k
    r=sqrt(16)*S
    T=U*sqrt(19*b*b+a*(1-b)**2+k*(2-b)**2+
                 h*(1+f-b)**2+(k-h)*(1-f-b)**2)+sqrt(4+(1+f)**2)*r
    return aggregate_bound([2,a,h,k-h],T,(3+f)*r,
                       [-b,1-2*b,3+f-3*b,3-f-3*b],e)


def sensitivity():
    # Allow all 36+k available visit counts that can accommodate 48 records.
    offsets=[i/50 for i in range(20,101)]
    ks=range(12,18)
    for eps in [0,1/24,1/12]:
        yield "pooled_projection",eps,None,min(projected(k,eps) for k in ks)
        yield "pooled_direct_1.5",eps,None,min(direct(k,eps,1.5) for k in ks)
        yield "pooled_direct_grid",eps,None,min(
                    max(direct(k,eps,b) for b in offsets) for k in ks)
        for f in [0,.25,.4,.45,.5,.75,1]:
            # For each endpoint pattern, any offset supplies a valid bound.
            # Take the strongest bound on the grid before minimizing over cells.
            yield "person_means",eps,f,min(max(means(k,h,eps,b,f) for b in offsets)
                               for k in ks for h in range(k+1))


def rows():
    for method,eps,f,minimum in sensitivity():
        for units in [1,10,12]:
            for a in [0,.5]:
                x=max(0,sqrt(minimum)-sqrt(17)*a/units)**2
                y=(sqrt(V19)+sqrt(17)*a/units)**2
                def multipliers(d):
                    return " ".join(str(m) for m in range(1,21)
                           if x-1e-8<=d*m*m/(17*units**2)<=y+1e-8)
                yield dict(method=method,regression_error_months=eps*12,
                    relative_interval_imbalance=f,minimum_V17_years2=minimum,
                    clinical_units_per_year=units,clinical_error_own_units=a,
                    minimum_fitted_V17_years2=x,maximum_fitted_V17_years2=y,
                    multipliers_16474=multipliers(16474),multipliers_32948=multipliers(32948))


def single_number():
    # Common visit number in the n=16 clinical block. Uncentered errors suffice.
    target=30679/16
    for method,err in [("baseline",0),("pooled_one_return",sqrt(33)*S),
                       ("pooled_two_returns",sqrt(2*33)*S),
                       ("person_means_two_returns",2*sqrt(16)*S)]:
        for a in [0,.5]:
            upper=(sqrt(V19)+err+sqrt(16)*a)**2
            yield dict(method=method,clinical_error_years=a,upper_V16_years2=upper,
                   minimum_whole_year_V16=target,excluded=upper<target)


def main(out):
    out.mkdir(exist_ok=True,parents=True)
    def save(values,name):
        pd.DataFrame(list(values)).to_csv(out/(name+".csv"),index=False,float_format="%.14g")
    save(rows(),"repeated_age")
    save(single_number(),"common_visit_number")


if __name__=="__main__":
    main(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("results"))
