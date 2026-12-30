"""Sequence-matched history question. Intervals include unreported within-subgroup covariance."""
from tables import *
from scipy.stats import t
from itertools import product

def subtract(a,b):
    # a MP sequence n=10; b prior MP n=5. Remaining 5 in the same sequence.
    m=2*a[0]-b[0]
    ss=9*a[1]**2-4*b[1]**2-10*(b[0]-a[0])**2
    return m,math.sqrt(max(ss/4,0))

def within(x,y):
    # x and y are reported (mean,sd) pairs.
    return [abs(x[1]-y[1]),x[1]+y[1]]
def single(p,q):
    ep=5e-3
    # Treat each printed number as an interval, use conservative independent extrema.
    # a and b summarize components in all 10 MP and 5 prior MP.
    def sd_bounds(a,b):
        dif=abs(a[0]-b[0])
        return np.sqrt(np.maximum(0,np.array([(9*(a[1]-ep)**2-4*(b[1]+ep)**2-10*(dif+2*ep)**2)/4,
                                          (9*(a[1]+ep)**2-4*(b[1]-ep)**2-10*max(dif-2*ep,0)**2)/4])))
    def uncertainty(a,b):
        return max(a[0]-b[1],b[0]-a[1],0),a[1]+b[1]
    sd_p=sd_bounds(p[0,1],q[0,0])
    sd_m=sd_bounds(p[1,0],q[1,0])
    lo,hi=uncertainty(sd_p,sd_m)
    lo2,hi2=uncertainty(p[0,0,1]+np.array([-ep,ep]),p[1,1,1]+np.array([-ep,ep]))
    # Restrict by total variance among 15 never users. n=5 MP with unknown
    # contrast variance and n=10 PM with unknown contrast variance. Contrast
    # means obtained separately. dd wall at .035 = .025 (MP) + .010 (PM).
    mnp=2*(p[1,0,0]-p[0,1,0])-q[2,0,0]
    bnp=p[1,1,0]-p[0,0,0]
    distance=abs(mnp-bnp)
    remmin=14*(q[2,1,1]-ep)**2-50/15*(distance+.035)**2
    remmax=14*(q[2,1,1]+ep)**2-50/15*max(distance-.035,0)**2
    lo=max(lo,math.sqrt(max(0,(remmin-9*hi2**2)/4)))
    hi=min(hi,math.sqrt(max(0,(remmax-9*lo2**2)/4)))
    assert lo<=hi
    gap=q[2,0,0]-mnp
    # Nominal independent-group Welch statistic. Its maximum uses the smallest possible SDs.
    # For equal n=5 the Welch degrees of freedom cannot exceed 8. The p-value lower
    # bound is conservative and is for a descriptive comparison, not randomization.
    smallest_se=math.sqrt(((q[2,0,1]-ep)**2+lo**2)/5)
    pmin=2*t.sf((abs(gap)+.030)/smallest_se,8)
    # Tighten with rigorous interval bounds within a grid. df = 4*(1+r)^2/(1+r^2)
    # for the ratio r of variances, maximal near 1. Use the largest df and largest
    # absolute t in each bin independently before minimizing the p lower bound.
    w=np.linspace(lo,hi,2049)
    c,d=q[2,0,1]-ep,q[2,0,1]+ep
    r=np.minimum(np.maximum(1,(w[:-1]/d)**2),(w[1:]/c)**2)
    maxdf=4*(1+r)**2/(1+r*r)
    maxt=(abs(gap)+.030)/np.sqrt((c*c+w[:-1]**2)/5)
    pmin=max(pmin,np.min(2*t.sf(maxt,maxdf)))
    return mnp,bnp,gap,lo,hi,pmin

def run(cache,out):
    r=read(cache);summ=[];wash=[]
    for key,(u,printed,q,v,coef,cp) in r.items():
        p=u[:,:,2,:].copy()
        if key=='CMAP_gap':p[1,0,0]*=-1
        a,b,g,lo,hi,pmin=single(p,q)
        mm,ms=subtract(p[1,0],q[1,0]);pm,ps=subtract(p[0,1],q[0,0])
        assert abs(a-(mm-pm))<.0151 and abs((a+2*b)/3-q[2,1,0])<.0251
        summ.append(dict(endpoint=key,prior_MP_M=q[1,0,0],prior_MP_P=q[0,0,0],
                         never_MP_M=mm,never_MP_P=pm,never_PM_M=p[1,1,0],never_PM_P=p[0,0,0],
                         prior_MP_D=q[2,0,0],never_MP_D=a,never_PM_D=b,history_gap_within_MP=g,
                         never_MP_D_sd_lower=lo,never_MP_D_sd_upper=hi,welch_p_conservative_floor=pmin))
        for tag,i in [('MP',1),('PM',0)]:
            start1,end1=u[i,0,:2,0]
            start2,end2=u[1-i,1,:2,0]
            wash.append(dict(endpoint=key,sequence=tag,first_change=end1-start1,
                           between_periods=start2-end1,second_change=end2-start2,
                           baseline_shift=start2-start1,endpoint_shift=end2-end1))
    save(out,'history',summ);save(out,'transitions',wash)
if __name__=='__main__':run(*inputs())
