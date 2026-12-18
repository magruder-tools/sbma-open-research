"""B06 checks using published aggregate numbers. Python 3.10+, standard library.

Sources and assumptions are in README.md. No observed person-level inputs.
"""
import csv
from fractions import Fraction as F
from math import comb, sqrt, ceil
from pathlib import Path
import sys

OUT = Path(sys.argv[1] if len(sys.argv) == 2 else 'results')
OUT.mkdir(parents=True, exist_ok=True)


def save(name, header, rows):
    with (OUT / (name+'.csv')).open('w', newline='') as f:
        c = csv.writer(f, lineterminator='\n')
        c.writerow(header.split())
        for row in rows:
            c.writerow([f'{float(x):.7f}' if isinstance(x, (float,F)) else x for x in row])


# Steinmetz et al., J Neurol 2022, Table 2. Rounding intervals include endpoints.
T, L, ST, SL = 5.59, 7.91, 2.07, 3.02
N, n = 29, 28
M, S = 44.6, 25.9
LAB = 3.47                      # Ulm Testosteron p.2, ng/mL = microgram/L
NIST = 1000/288.4244            # NIST Chemistry WebBook, CAS 58-22-0
assert 3.467 < NIST < LAB


def cauchy(a, d, N=N, n=n):
    """Product mean enclosure using the pair count and zero-padding LH for one missing value.
    The infimum uses the two low means. The derivative wrt L of the radius is
    at most 2.075 * sqrt(N*n*(N-n)/N) / n, much smaller than the T mean.
    We also check other denominators conditionally, as indicated in output.
    """
    def end(sign):
        t, l = T + sign*.005, L + sign*.005
        rad = (ST+.005)*sqrt((N-d)*((n-d)*(SL+.005)**2+n*(N-n)/N*l*l))/n
        return a*(t*l+sign*rad)
    return [end(-1), end(1)]


def means():
    rows=[]
    for N1,n1 in [(29,28), (28,28), (30,28)]:
        for d in (1,0):
            for factor in (1., NIST, LAB):
                lo, hi = cauchy(factor, d, N1, n1)
                if factor > 1:
                    assert lo > M+.05
                rows.append([N1,n1,d,factor,lo,hi,M*factor,S*factor,138/factor])
    save('product', 'T_n LH_n ddof T_factor bound_low bound_high rescaled_44_6 rescaled_25_9 mass_product_at_138',rows)

    # A correlation bound using only the testosterone maximum and Cauchy.
    # All SI products <138 would entail mean mass product <39.81.
    # Bounds use population covariance even if the reported SD used divisor n-1.
    # tbar_paired >= (29*5.585 - 10.55)/28. SDpaired <= 2.075*sqrt(29/28).
    tlo = (N*(T-.005)-10.55)/n
    lc = L-.005
    cov_upper = 39.81 - tlo*lc
    r_upper = cov_upper/((ST+.005)*sqrt(N/n)*(SL+.005))
    assert r_upper < 0
    # Querin et al., JNNP 2016 Table 2 uses SI directly. Permit rounding.
    qcov_low = 135.165 - 19.25*6.845
    qcov_high = 135.175 - 19.15*6.835
    save('covariance','min_paired_mean_T_if_Tmax_le_10_55 max_mass_cov_if_all_below max_r_if_all_below Querin_min_SI_cov Querin_max_SI_cov',
         [[tlo,cov_upper,r_upper,qcov_low,qcov_high]])

    # Cantelli applied to the empirical distribution. All counted high are
    # assumed to be on the upper side of one common threshold; extra lows
    # cannot reduce the number necessarily above 15.2.
    sh=[]
    for nn in (29,28,30):
        mu, sd, cut=60.25,21.15,15.2
        k=ceil(nn*(mu-cut)**2/(sd**2+(mu-cut)**2))
        sh.append([nn,k,mu-sd*sqrt(8/(nn-8))])
    assert sh[0][1]==24
    save('shbg','n lower_bound_above_15_2 minimum_common_upper_cutoff_if_eight_high', sh)


def shbg_alternative():
    # Test compatibility of the article's 8 high with the thesis's 76.70 limit.
    # Remove one reported value at each endpoint and solve the two-mass moment
    # problem for the remaining 27, requiring 20 below and 7 above that limit.
    rows=[]
    for d in (0,1):
        m,s,a,b=60.28,21.1,23.32,97.4
        center=(29*m-a-b)/27
        var=((29-d)*s*s+29*m*m-a*a-b*b)/27-center**2
        lo=center-sqrt(7*var/20)
        hi=center+sqrt(20*var/7)
        assert 20.6 < a < lo < 76.7 < hi < b
        assert abs(20*lo+7*hi+a+b-29*m)<1e-7
        assert abs(20*lo*lo+7*hi*hi+a*a+b*b-(29-d)*s*s-29*m*m)<1e-7
        rows.append([d,m,s,a,b,76.7,8,'yes'])
    save('shbg_alternative','ddof target_mean target_sd min max upper_limit high_count feasible',rows)


def extremes():
    # Conditional on the unconverted mass product mean and SD. Two alternative
    # support arguments. The second uses only thesis ranges, no reported flags.
    out=[]
    n=28
    for source, m, h in [('reported_zero_under_mass_rule',0,138),
                         ('thesis_ranges_only',2.405*2.585,10.55*14.65)]:
        # At most one above the converted threshold cannot reach the minimum total.
        tmax1 = h+(n-1)*39.81
        assert tmax1 < n*44.55
        # At least 27 above the converted threshold imposes these sorted lower
        # bounds: one at m, 27 at 138/3.47. Raising the largest first maximizes
        # sum of squares at fixed total (convexity). Give it the largest total
        # and subtract only the smallest possible correction for the mean.
        c=138/LAB
        b=n*44.65 - (m+25*c+h)
        assert c <= b <= h
        sdmax=sqrt((m*m+25*c*c+b*b+h*h-n*44.55**2)/27)
        assert sdmax < 25.85
        out.append([source,m,h,tmax1,n*44.55,sdmax,25.85,2,26])
    save('conditional_bounds','support lo hi max_total_if_at_most_one min_total sd_upper_if_at_least_27 sd_lower lower_n upper_n',out)


# Exact certificate for a conditional upper bound on SD under all SI products <138.
# U >= (T L - 38.3)^2 is checked over the entire allowed domain, not at sampled points.
def bernstein_bound(p,a,b,pieces=64):
    """For polynomial p(x) with coefficients in ascending powers, enclose it
    by Bernstein coefficients after mapping subintervals to [0,1]. Exact rational arithmetic.
    """
    d=len(p)-1
    vals=[]
    for j in range(pieces):
        u=a+(b-a)*j/pieces
        h=(b-a)/pieces
        # power coefficients P(u+h*s)
        q=[h**i*sum(p[k]*comb(k,i)*u**(k-i) for k in range(i,d+1)) for i in range(d+1)]
        for i in range(d+1):
            vals.append(sum(F(comb(i,k),comb(d,k))*q[k] for k in range(i+1)))
    assert min(vals)>0
    return min(vals)


def spread():
    a,b,c=F('2.405'),F('10.55'),F('39.81')
    e,f=F('2.585'),F('14.65')
    t,l,r=F('5.59'),F('7.91'),F('38.3')
    gt,gl=F('10.6'),F('5.7')
    assert a*a>gl and c*F('3.467')>138
    # U = A + B*T + gt*T^2 + C*L + gl*L^2
    A=-65+126*t+gt*t*t+89*l+gl*l*l
    B=-126-2*gt*t
    C=-89-2*gl*l
    def fixed(y):
        return [A+C*y+gl*y*y-r*r,B+2*y*r,gt-y*y]
    # U-(TL-r)^2 is concave in L for T>=a, so it suffices to test the two
    # endpoints in L. On L=c/T multiply through by T^2, positive throughout.
    edges=[
        ('L_min',fixed(e),a,b),
        ('L_max',fixed(f),a,c/f),
        ('product_cap_times_T_squared',[gl*c*c,C*c,A-(c-r)**2,B,gt],c/f,b),
        ('T_only_nonnegative',[365+126*t+gt*t*t,B,gt],a,b)]
    assert a<c/f<b and b*e<c
    checks=[[name,x,y,bernstein_bound(p,x,y)] for name,p,x,y in edges]
    save('certificate','edge T_min T_max smallest_Bernstein_coefficient',checks)
    # The unmatched T contributes its nonnegative surrogate. The denominators
    # N and n maximize second moments under either SD convention.
    err=F('.005')
    upper=-65*n+365+126*err*N+89*err*n+gt*N*(F('2.075')**2+err**2)+gl*n*(F('3.025')**2+err**2)
    assert upper*F('3.47')**2 < 27*F('25.85')**2
    save('spread','mass_squared_error_upper max_SI_sd_if_all_below min_printed_SI_sd',
         [[upper,LAB*sqrt(upper/27),25.85]])


def ecg():
    # Thesis Table 11. The grouping is the one in that table alone.
    a,b=19,10
    n=a+b
    mixed=(a*5.68+b*5.41)/n
    assert round(mixed,2)==5.59
    out=[]
    for d in (0,1):
        f=sqrt(a*b/(n*(n-d)))
        within_low=(n-d)*2.065**2-a*b/n*.28**2
        # Welch variance = within SS_1/[a(a-1)] + within SS_0/[b(b-1)].
        # Minimum over all nonnegative allocations occurs at the larger n.
        t_upper=.28/sqrt(within_low/(a*(a-1)))
        out.append([d,mixed,.26,.28,.26*f/2.075,.28*f/2.065,t_upper])
        assert t_upper<.48
    save('ecg','ddof weighted_mean diff_min diff_max r_min r_max Welch_abs_t_upper',out)


if __name__=='__main__':
    means()
    shbg_alternative()
    extremes()
    spread()
    ecg()
