"""H06c. Range restrictions using marginal and product variances."""
from identity import *
from scipy.optimize import brentq
from scipy.optimize import minimize_scalar
def stats(g):
    n,x,s,y,h,z,w=g
    vy=h*h*(n-1)/n
    vz=w*w*(n-1)/n
    # If X >= a, (E[(X-a)Y])^2 <= E[X-a] E[(X-a)Y^2].
    # Hence Cov(XY,Y) >= a Var(Y)+(z-a*y)*(z-x*y)/(x-a).
    def lower(a):return a*vy+(z-a*y)*(z-x*y)/(x-a)
    high=sqrt(vy*vz)
    assert z>x*y
    maxA=brentq(lambda a:lower(a)-high,-100,x-1e-7)
    return maxA,lower(10),high
def max_sd(n,mean,low,high):
    # At fixed sum a bounded sample maximizes energy at endpoints with at most one interior.
    q=n*(mean-low)/(high-low);k=int(q)
    return (high-low)*sqrt((k+(q-k)**2-q*q/n)/(n-1))
def tests():
    g=arms['Italy_control'];n=g.n
    for mode in ['printed','rounding']:
        if mode=='printed':
            x=g;ms=[g.l]
        else:
            # For X>=10, the covariance bound at 10 is smallest for large means x,y
            # and small z since z-xy>0, z-10y>0 and x>10. The expression
            # a*vy - sqrt(vy*vz) is increasing in h on this domain for a>=10.
            assert 2*10*3.55>43.85
            x=Arm(n,16.25,4.4,4.85,3.55,82.65,43.85)
            ms=[4.75,4.85]+[1+7*k/60 for k in range(61) if 4.75<=1+7*k/60<=4.85]
        maxA,minimum,high=stats(x)
        yield dict(mode=mode,upper_limit_on_minimum_T=maxA,
                   minimum_cov_if_T_at_least_10=minimum,Cauchy_max_cov=high,
                   largest_LH_SD_if_between_1_and_8=max(max_sd(n,m,1.,8.) for m in ms),
                   conservative_unconditional_LH_SD_bound=3.5*sqrt(n/(n-1)),
                   lowest_allowed_printed_LH_SD=x.sl)
if __name__=='__main__':put('reference_bounds',tests())
