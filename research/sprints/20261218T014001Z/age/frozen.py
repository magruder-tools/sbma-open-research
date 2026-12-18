"""P39. Exact aggregate bound on carrying baseline age forward.
No clinical records are used or constructed. All arithmetic in bounds is rational.
"""
from fractions import Fraction as F
from pathlib import Path
from itertools import product
import csv
import sys

D = 452841853
L = 15703
W = F(D, 11 * 48 * 12**2)
G = F(L, 11 * 48 * 12)
DELTA = G - F("1.5")
MU = F("174.35")
TAUC, TAUS = F("1.00306"), F("3.01200")
VC, VS = 11 * F("10.75")**2, 18 * F("9.35")**2


def aggregate_patterns(N, n, cap):
    """Numbers of people at each possible multiplicity and rounding sign."""
    for k in product(range(N+1), repeat=cap):
        counts = (N-sum(k),) + k
        if counts[0] < 0 or sum(i*c for i,c in enumerate(counts)) != n:
            continue
        if cap == 3 and counts[2]+counts[3] > 17:
            continue
        for pos in product(*(range(c+1) for c in k)):
            # (count, multiplicity, rounding-error sign).
            # At multiplicity 0 the sign has no effect.
            cells = [(c-p, i, -1) for i,(c,p) in enumerate(zip(counts,(0,)+pos))]
            cells.extend((p, i, 1) for i,p in enumerate(pos,start=1))
            yield N-counts[0], counts[-1]*cap==n, [z for z in cells if z[0]]


def shifts(N,n,cap,tau,mu,eps):
    """Return upper bounds on W_g + mu*shift_g, minus tau*V_g."""
    assert tau > cap and eps >= 0
    rows = []
    for present,full,cells in aggregate_patterns(N,n,cap):
        u = sum(c*w*s for c,w,s in cells)*eps/n
        constant = n*(eps*eps-u*u)+mu*u
        # Sherman-Morrison identity, collecting contributions by cell
        B, M, Z = F(0), F(0), F(n)
        for c,w,s in cells:
            b = 2*w*(s*eps-u)+mu*(F(w,n)-F(1,N))
            B += c*b*b/(tau-w)
            M += c*b*w/(tau-w)
            Z += F(c*w*w)/(tau-w)
        rows.append((present,full,constant+(B-M*M/Z)/4))
    return rows


def cauchy_bound(eps):
    # Earlier, weaker upper bound minimizing the mean-shift loss analytically.
    # These rational multipliers were tuned numerically only to get a valid bound.
    t = (F("0.00306"), F("0.00400"))
    cap = sum((1+v)*V+(1+1/v)*n*eps**2
              for v,V,n in zip(t,(VC,3*VS),(11,48)))
    inv = sum(1/((1+v)*a)+1/((1+1/v)*n)
              for v,a,n in zip(t,(132,304),(11,48)))
    return cap-DELTA**2/inv


def calculations():
    # Control and case means are at least DELTA closer in Table 1 than in P32.
    exact = VC+3*VS-DELTA**2/(F(1,132)+F(1,304))
    yield ("exact_month_once_or_carried","sample",F(0),"mean_gap",None,None,exact)
    eps = F(1,24)
    yield ("nearest_or_completed_month","sample",eps,"cauchy",None,None,cauchy_bound(eps))
    for scenario,eps in [("nearest_or_completed_month",F(1,24)),
                         ("half_of_31_days",F(31,730)),("one_month",F(1,12)),
                         ("half_of_year",F(1,2))]:
        c = shifts(12,11,1,TAUC,MU,eps)
        s = shifts(19,48,3,TAUS,MU,eps)
        assert len(c)==12
        for sd,vc,vs in [("sample",VC,VS),("population",VC*12/11,VS*19/18)]:
            common = TAUC*vc + TAUS*vs + max(v for _,_,v in c) - MU*DELTA
            for name,condition in [
                ("all_multiplicities",lambda n,full:True),
                ("integer_D",lambda n,full:not full),
                ("at_least_18",lambda n,full:n>=18)]:
                opts = [v for n,full,v in s if condition(n,full)]
                bound = common + max(opts)
                yield (scenario,sd,eps,name,len(c),len(opts),bound)


def main(out):
    assert D%3==1 and DELTA>0
    out.mkdir(exist_ok=True,parents=True)
    with (out/"frozen.csv").open("w",newline="") as fp:
        cw = csv.writer(fp)
        cw.writerow(["error_scenario","SD_definition","half_width_years","bound",
                     "control_patterns","case_patterns","upper_SS_years2",
                     "required_SS_years2","required_minus_bound","excluded",
                     "exact_upper_numerator","exact_upper_denominator"])
        for name,sd,eps,method,c,s,b in calculations():
            if name=="nearest_or_completed_month" and sd=="sample":
                if method=="integer_D":
                    assert b<W
                if method in ["all_multiplicities","cauchy"]:
                    assert b>=W
            cw.writerow([name,sd,float(eps),method,c,s,float(b),float(W),float(W-b),
                         b<W,b.numerator,b.denominator])
    print("Required within-group SS",float(W),"gap",float(G))


if __name__=="__main__":
    main(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("results"))
