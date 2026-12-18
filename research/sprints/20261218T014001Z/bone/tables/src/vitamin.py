"""B08k. Sensitivity of aggregate partial correlations in Kawase 2025.
Vitamin D moments, Table 3. Repeat lengths and pairing, Table 1, S2 and S3.
"""
from aggregate import save
from repeat import allmoments,pvalue
import numpy as np
from scipy.stats import t
from scipy.optimize import brentq
from math import sqrt
def interval(n,m,mean,sd):
    r=(sd+.05)*sqrt((n-1)*(n-m)/(m*n))
    return mean-.05-r,min(mean+.05+r,(mean+.05)*n/m)
def partial(x,y,z):return (x-y*z)/sqrt((1-y*y)*(1-z*z))
def primary():
    r=[]
    for P,Q,R,H in allmoments():
        r.append((P-18*(P+R)/104)/sqrt((Q+H-(P+R)**2/104)*(18*86/104)))
    # Round out, not toward the proposed effect.
    assert min(r)>.136 and max(r)<.142
    u=sqrt((.295**2-.142**2)/(1-.142**2))
    assert abs(partial(-.295,.142,-.142/.295)+u)<1e-12
    a=interval(20,18,13.2,4.2)
    b=interval(89,86,15.8,5.9)
    assert a[1]<b[0]
    row=dict(minimum_abs_adjusted=u,reference_p=pvalue(u,104,1),
      pos_low=a[0],pos_high=a[1],neg_low=b[0],neg_high=b[1],
      required_abs_D_count=.1935/.305,required_abs_D_history=.136/.305,
      count_p_adjusted_at_zero=pvalue(partial(.194,-.30,0),104,1),
      negative_D_count_abs_at_nominal_05=brentq(lambda z:pvalue(partial(.194,-.30,-z),104,1)-.05,0,.2))
    # Numeric lower bound with no integer-length requirement.
    bmax=1.60*sqrt(18*86/104)/(sqrt(103)*4.15)
    row['binary_max_continuous']=bmax
    row['abs_adjusted_continuous']=sqrt((.295**2-bmax**2)/(1-bmax**2))
    save('vitamin_primary',[row])
def profile(cap):
    # For any outcome zero in all 86 negatives, explained SS cannot exceed
    # positive-group within SS plus between-group SS. Bound by completing the square.
    A=18*86/104
    q=20*18/2
    vals=[]
    # Convex numerator and concave positive denominator for ratio of explained
    # to residual SS imply an upper bound at a box corner. See text.
    for m in [15.75,15.85]:
        for h in range(4):
            b=(89*m-h*cap)/86
            assert b>13.25
            upper=19*4.25**2+A*q/(q-A)*(b-13.15)**2
            lower=88*5.85**2-h*(cap-m)**2-(3-h)*m*m-(h*cap-3*m)**2/86
            vals.append(sqrt(upper/(upper+max(0,lower))))
    return max(vals)
def simple(cap):
    # Coarser check that avoids optimizing a shared numerator and denominator.
    A=18*86/104
    b=89*15.85/86
    upper=19*4.25**2+A*180/(180-A)*(b-13.15)**2
    lower=88*5.85**2-3*89/86*max(15.85,cap-15.75)**2
    return sqrt(upper/(upper+max(0,lower)))
def scenarios():
    rows=[]
    for cap in [30,35,38,40,42,43,43.75,44,45]:
        c=profile(cap)
        assert simple(cap)+1e-12>=c
        # Denominator of partial correlation <= 1. Positive numerator gives a sign guarantee.
        num=.1935-.305*c
        rows.append(dict(hypothetical_ceiling=cap,simple_upper=simple(cap),upper=c,
          minimum_numerator=num,lower_adjusted_when_positive=num if num>0 else '',
          min_binary_partial=partial(.136,-.305,-c),max_binary_partial=partial(.142,-.305,0)))
    save('vitamin_sensitivity',rows)
    print('Ceiling where the sign guarantee ends',brentq(lambda cap:profile(cap)-.1935/.305,43,44))
if __name__=='__main__':primary();scenarios()
