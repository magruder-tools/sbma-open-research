"""P39 precision check. Evaluate only bounds on the joint means as a grid.
Depends on frozen.py. No estimates of ages, scores, or single-group sums are saved.
"""
from fractions import Fraction as F
from pathlib import Path
import csv
import sys
sys.dont_write_bytecode = True
from frozen import G, W, TAUC, TAUS, MU, DELTA, L, VC, VS, shifts


def positive_gap_bound(z, eps):
    # z is the downward control mean shift from the displayed central value.
    # The actual shift might be smaller by 0.05.
    zs = G-F("1.4")-z
    muc = 2*132*F("0.97")*max(F(0),z-F("0.05"))
    mus = 2*304*F("0.97")*max(F(0),zs-F("0.05"))
    bc = max(v for _,_,v in shifts(12,11,1,TAUC,muc,eps))
    bs = max(v for _,full,v in shifts(19,48,3,TAUS,mus,eps) if not full)
    bound = TAUC*VC + TAUS*VS + bc + bs - muc*(z-F("0.05")) - mus*(zs-F("0.05"))
    return bound, mus-muc


def upper_mean_grid(eps,offset):
    # For fitted mean case age less than fitted control age, required shift
    # exceeds G+1.3. A single multiplier handles all such means.
    bc = max(v for _,_,v in shifts(12,11,1,TAUC,MU,eps))
    bs = max(v for _,full,v in shifts(19,48,3,TAUS,MU,eps) if not full)
    opposite = TAUC*VC + TAUS*VS + bc + bs - MU*(G+F("1.3"))
    # The resulting upper functions are affine in z for fixed multipliers.
    # Bound both infinite tails using their value at an endpoint and slope.
    left,right = F("0.45"),F("1.05")
    lc,lslope = positive_gap_bound(left,eps)
    rc,rslope = positive_gap_bound(right,eps)
    assert lslope>0>rslope
    # Central possibilities all have control mean between 55 and 63 years.
    assert 55<F("59.4")-offset-right<F("59.4")-offset-left<63
    grid = [F("59.4")-offset-F(q,12*11) for q in range(55*12*11,63*12*11)
            if (48*q+L)%11==0]
    central = [positive_gap_bound(z,eps)[0] for z in grid if left<z<right]
    return max(central+[lc,rc,opposite])


def main(out):
    out.mkdir(exist_ok=True,parents=True)
    with (out/"month_grid.csv").open("w",newline="") as fp:
        cw = csv.writer(fp)
        cw.writerow(["half_width_years","offset_years","upper_SS_years2",
                     "required_SS_years2","required_minus_bound","excluded",
                     "exact_upper_numerator","exact_upper_denominator"])
        for eps in [F(1,24),F(31,730)]:
            for offset in [F(0),F(1,24)]:
                b = upper_mean_grid(eps,offset)
                cw.writerow([float(eps),float(offset),float(b),float(W),float(W-b),
                             b<W,b.numerator,b.denominator])


if __name__=="__main__":
    main(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("results"))
