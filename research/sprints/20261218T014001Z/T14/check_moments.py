"""Independent audit of JASMITT-06DB aggregate first-swallow scores.
Python 3.10+, standard library. No input files or participant observations.
Only the printed means, SDs, ranges and counts are used. All tests of
inequalities use exact rationals. Printed decimals use nearest rounding.
"""
from fractions import Fraction as F
from math import sqrt

# (n, baseline mean, SD, end mean, SD, change mean, SD)
# K100 p35 Table 2.7.3.3-9 and K107 p111 Table 2.7.6.3-4
baseline = ((98,20.30,27.077), (97,18.56,26.516))
# K105 p13 Table 2.7.6.1-4
below50 = ((83,10.05,11.230), (82,8.18,9.052))
# K105 pp15–16 Tables 2.7.6.1-6, -8
restricted = ((79,9.17,10.370,8.16,7.353,-1.01,8.933),
              (77,7.77,8.283,8.03,7.182,.25,7.161))
inclusive = ((98,20.30,27.077,15.22,20.374,-5.08,20.959),
             (96,18.65,26.641,18.83,24.555,.18,18.152))
# K101 p43 Table 2.7.3.3-17. Baseline strata <5, [5,20), >=20.
strata = (((27,1.80,.912,4.24,3.409,2.44,3.194),
           (41,7.83,3.299,9.18,9.510,1.35,9.187),
           (30,54.,26.891,33.37,27.366,-20.63,31.342)),
          ((33,2.06,1.059,5.12,8.527,3.06,8.456),
           (38,7.83,3.030,13.86,13.961,6.03,13.278),
           (25,57.,26.418,44.50,31.705,-12.50,26.536)))
# Upper endpoints of the rounding intervals for the printed maxima.
max_change = (F('70.05'),F('48.05'))
delta_m,delta_s = F('0.005'),F('0.0005')

def interval(row,j,pop=False):
    """Bounds on sum and sum of squares, including rounding, j=1,3,5."""
    n=row[0]
    m,s=(F(str(x)) for x in row[j:j+2])
    f=n if pop else n-1
    S=(n*(m-delta_m),n*(m+delta_m))
    Q=(n*max(abs(m)-delta_m,F(0))**2+f*(s-delta_s)**2,
       n*(abs(m)+delta_m)**2+f*(s+delta_s)**2)
    return S,Q

def residual(main,others,j,pop=False):
    # main minus the sum of intervals for the other sets.
    ans=[]
    for k in (0,1):
        a=interval(main,j,pop)[k]
        b=[interval(other,j,pop)[k] for other in others]
        ans.append(tuple(a[u]-sum(bb[1-u] for bb in b) for u in (0,1)))
    return ans

def show(v):
    return '['+', '.join(f'{float(t):.6f}' for t in v)+']'

def upper_bound_check(row,cut,pop=False):
    n=row[0]
    m=F(str(row[1]))+delta_m
    s=F(str(row[2]))+delta_s
    f=n if pop else n-1
    # If max minus mean = u, residuals at the other n−1 positions
    # sum to −u. Hence f*s^2 >= u^2 + u^2/(n−1).
    return cut>m and n*(cut-m)**2 >= f*(n-1)*s**2

def check_placebo(pop=False):
    b,r,i,l=below50[1],restricted[1],inclusive[1],strata[1][:2]
    S,Q=residual(b,[r],1,pop)
    print('Baseline below 50 minus restricted pairs, sum and sum of squares',show(S),show(Q))
    assert b[0]-r[0]==5
    assert all(upper_bound_check(x,27,pop) for x in l)
    assert Q[0] > 27*S[1]
    print('At least one of the five outside R has baseline above 27.')
    assert baseline[1][0]-i[0]==1
    assert residual(baseline[1],[i],1,pop)[0][1]<11
    # Thus unpaired baseline is below 11, another of the five.
    # All baseline readings in L are <=27, independent of grouping label.
    # So at most 3 L pairs are absent from R.
    k=3
    nmax=r[0]-sum(x[0] for x in l)+k
    assert nmax==9
    S,Q=residual(r,l,5,pop)
    print('R minus L, change sum and sum of squares',show(S),show(Q))
    m=max_change[1]
    assert m>27  # d>=−X since Y>=0.
    smax=S[1]+k*m
    qmax=Q[1]+k*m**2
    assert smax<0
    qmin=smax**2/nmax
    assert qmin>qmax
    print(f'Remaining R outside L, n <= {nmax}, sum <= {float(smax):.6f}, '
          f'sum of squares <= {float(qmax):.6f}, required >= {float(qmin):.6f}')
    # Smallest change cap that lets this particular necessary condition pass.
    # S' + k*c remains negative throughout 0..60.
    assert S[1]+k*60<0
    lo,hi=F(0),F(60)
    for _ in range(60):
        c=(lo+hi)/2
        if (S[1]+k*c)**2 > nmax*(Q[1]+k*c*c):
            lo=c
        else:
            hi=c
    print(f'Necessary magnitude cap for three omitted pairs >= {float(lo):.5f}')
    # Countercheck. A fourth omission would evade this inequality alone.
    assert (S[1]+4*m)**2 <= (nmax+1)*(Q[1]+4*m*m)
    print('With four omissions instead, this inequality alone would pass.')

def check_controls():
    for arm,tag in enumerate(('active','placebo')):
        i,r,ss=inclusive[arm],restricted[arm],strata[arm]
        assert sum(x[0] for x in ss)==i[0]
        for j in (1,3,5):
            assert all(a<=0<=b for a,b in residual(i,ss,j))
        print(tag,'three strata jointly compared with inclusive',
              'all six separate sum/sum-of-square intervals overlap')
        # Covariance diagnostic for the 19 excluded pairs at printed centers.
        # This is a necessary check, not evidence of exact nesting.
        n,m=i[0],r[0]
        css=[(n-1)*i[j+1]**2-(m-1)*r[j+1]**2
             -n*m/(n-m)*(i[j]-r[j])**2 for j in (1,3,5)]
        xy=(css[0]+css[1]-css[2])/2
        corr=xy/sqrt(css[0]*css[1])
        assert min(css)>0 and abs(corr)<1
        print(tag,f'putative omitted set n={n-m}, X,Y r={corr:.6f}')
    # The active arm has no contradiction from the analogous count test.
    l=strata[0][:2]
    S,Q=residual(restricted[0],l,5)
    k=1
    m=max_change[0]
    n=restricted[0][0]-sum(x[0] for x in l)+k
    assert (S[1]+k*m)**2<=n*(Q[1]+k*m*m)
    print('Active arm passes this inequality if at least one low-bin pair is omitted.')

if __name__=='__main__':
    check_controls()
    for pop in (False,True):
        print('Placebo. SD convention:', 'population' if pop else 'sample')
        check_placebo(pop)
