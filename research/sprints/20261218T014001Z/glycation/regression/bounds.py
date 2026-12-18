"""Jerg 2013, Tables 2-4. Aggregate-only conditional inequalities, computed conservatively."""
from math import sqrt,log,exp,expm1
from pathlib import Path
import csv
from scipy.stats import t
from scipy.optimize import brentq
def simple(q):
    """Suppose E minus S after exclusions <= q. Lower-bound the full difference in log means."""
    # Pop SD with outward rounding also covers SD using n-1.
    amax=475.25+81.05*sqrt(7/46)
    bmin=522.55-114.55/sqrt(52)
    amin=bmin-q
    bmax=amax+q
    assert amin>475.25 and bmax<522.55
    ms=(46*log(amin)+7*log((53*475.25-46*amin)/7))/53
    U=53*114.55**2-53*52*(522.55-bmax)**2
    L=bmin-sqrt(U*51/52)
    if L<=0:return -float('inf')
    # The second-order Taylor remainder is the integral of -(1-s)/(b+s*(x-b))^2.
    # It is most negative at the smallest possible b and x.
    C=(L/bmin-1-log(L/bmin))/(L-bmin)**2
    me=(52*log(bmin)+log(53*522.55-52*bmin)-C*U)/53
    return me-ms
def curvature(x):
    return (expm1(x)-x)/x**2
def main():
    delta=.084585
    Vmax=104*26.5*(.084595/t.isf(.02775/2,104))**2
    Vmin=104*26.5*(delta/t.isf(.02765/2,104))**2
    se=.092655/t.isf(.21075/2,100)
    D=374/53
    ds=.092655*sqrt(D)
    other=.001105*sqrt(53*(10.75**2+14.95**2))+.008965*4.55*sqrt(106)+.009485*sqrt(760/53)
    # r is a lower bound on the diabetes sum of squares after removing all other columns.
    r=0.
    for _ in range(8):
        k=other*sqrt(D-r)
        upper=ds**2+other**2+2*.092655*k
        r0=(Vmin-upper)/(100*se**2)
        assert r0<=D
        r=max(r,r0)
    L=-.092655*D-other*sqrt(D-r)
    c=curvature(sqrt(Vmax*52/53))
    h=log((475.15+522.55*exp(-.084595))/(2+c*Vmax/53))
    xs=475.25+81.05*sqrt(52)
    xe=522.65+114.55*sqrt(52)
    for _ in range(6):
        cs=curvature(log(xs)-h)
        ce=curvature(log(xe)-h-delta)
        h=max(h,log((475.15/cs+522.55*exp(-.084595)/ce)/(1/cs+1/ce+Vmax/53)))
    Us=L+8*h+delta
    gap=(53*522.55-xe)/52-(53*475.25-7*exp((Us-log(xe))/7))/46
    lg=delta+L/46-(1/46+1/52)*(log(xe)-h-delta)
    q=brentq(lambda q:simple(q)-.084595,0.,2.)
    assert simple(1.79)>.084595 and gap>11.25 and expm1(lg)>.019
    # A second, coarsened check avoids reliance on digits near the stated thresholds.
    assert Vmin>3.952 and Vmax<3.959 and h>6.143 and L> -1.165
    s=53*475.25-7*exp((-1.165+8*6.143+delta-log(1349))/7)
    coarse=(53*522.55-1349)/52-s/46
    assert coarse>11.21
    values={'minimum_log_difference_if_raw_gap_1.79_or_less':simple(1.79),
      'simple_bound_crossing':q,'V_min':Vmin,'V_max':Vmax,'se_D_max':se,
      'diabetes_norm_squared':D,'other_term_norm_upper':other,
      'diabetes_residual_norm_squared_lower':r,'centered_diabetes_sum_lower':L,
      'sbma_log_mean_lower':h,'arithmetic_gap_lower':gap,'log_gap_lower':lg,
      'geometric_ratio_lower':exp(lg),'coarsened_gap_lower':coarse}
    with (Path(__file__).resolve().parent/'bounds.csv').open('w') as out:
        w=csv.writer(out,lineterminator='\n')
        w.writerow(['quantity','bound'])
        for k,v in values.items():w.writerow([k,format(v,'.11g')])
if __name__=='__main__':main()
