"""H02a, H06. Aggregate decomposition and uncertainty. No individual measurements."""
from math import sqrt,log,exp
from itertools import product
from pathlib import Path
from collections import namedtuple
import csv
from scipy.stats import t,norm
root=Path(__file__).resolve().parent
Arm=namedtuple('Arm','n t st l sl u su')
# Total testosterone nmol/L, LH IU/L, ASI = product; mean then SD.
# Querin Table 2, Kawase Table 1, Supplementary Table 2.
arms={'Italy_case':Arm(73,19.2,7.1,6.84,3.6,135.17,99.6),
      'Italy_control':Arm(60,16.2,4.4,4.8,3.6,82.7,43.8),
      'Japan_case':Arm(109,28.2,14.2,5.4,3.1,158.5,120.5),
      'Japan_control':Arm(21,23.5,11.9,4.2,2.8,110.6,113.4),
      'Japan_history':Arm(20,22.7,9.9,5.5,3.7,122,67.5),
      'Japan_other':Arm(89,29.5,14.7,5.4,3.,166.7,128.3)}
def put(name,rows):
    rows=list(rows)
    path=root/'results';path.mkdir(exist_ok=True)
    with (path/(name+'.csv')).open('w') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
def corners(k):
    g=arms[k];steps=[.05]*6
    if k=='Italy_case':steps[2]=.005;steps[4]=.005
    return [Arm(g.n,*[x+y*z for x,y,z in zip(g[1:],steps,sgn)]) for sgn in product([-1,1],repeat=6)]
def within(g):
    n,x,s,y,h,z,w=g
    e=x*y;v=z-e
    # empirical covariance uses divisor n. Correlation uses matched divisors.
    r=n*v/((n-1)*s*h)
    sd0=s*h*sqrt(n-1)/n
    return dict(product_of_means=e,empirical_covariance=v,pearson_r=r,
                permutation_sd=sd0,deviation_in_permutation_sd=v/sd0,
                product_sd=g.su,independent_sd=sqrt((x*h)**2+(y*s)**2+(s*h)**2),
                lower_after_removing_one=z-w/sqrt(n),upper_after_removing_one=z+w/sqrt(n))
def profile():
    for k,g in arms.items():
        m=within(g)
        trial=[within(p) for p in corners(k)]
        limits={j+lab:f(a[j]for a in trial)for f,lab in [(min,'_lo'),(max,'_hi')]
                for j in ('product_of_means','empirical_covariance','pearson_r')}
        yield dict(arm=k,n=g.n,**m,**limits)
def delta(a,c):
    t=(a.t-c.t)*(a.l+c.l)/2
    l=(a.l-c.l)*(a.t+c.t)/2
    z=a.u-c.u
    v=z-t-l
    assert abs((a.t*a.l-c.t*c.l)-(t+l))<1e-10
    correction=(a.u-a.t*a.l)/(a.n-1)-(c.u-c.t*c.l)/(c.n-1)
    return dict(ASI_difference=z,marginal_part=t+l,T_part=t,LH_part=l,pairing_part=v,
                marginal_part_unbiased=t+l-correction,pairing_part_unbiased=v+correction)
def pairs():
    for k in ['Italy_case','Japan_case','Japan_history','Japan_other']:
        lab=k.split('_')[0]+'_control'
        yield k,lab
def diffs():
    for i,j in pairs():
        center=delta(arms[i],arms[j])
        checks=[delta(a,c) for a,c in product(corners(i),corners(j))]
        for name,x in center.items():
            yield dict(arm=i,vs=j,measure=name,estimate=x,low=min(k[name] for k in checks),
                       high=max(k[name] for k in checks))
def compare(a,c,v,s):
    x,y=getattr(a,v),getattr(c,v)
    u,w=getattr(a,s)**2/a.n,getattr(c,s)**2/c.n
    df=(u+w)**2/(u*u/(a.n-1)+w*w/(c.n-1))
    se=sqrt(u+w)
    sp=sqrt(((a.n-1)*getattr(a,s)**2+(c.n-1)*getattr(c,s)**2)/(a.n+c.n-2)*(1/a.n+1/c.n))
    return dict(n1=a.n,n2=c.n,delta=x-y,se=se,df=df,
      welch_low=x-y-t.ppf(.975,df)*se,welch_high=x-y+t.ppf(.975,df)*se,
      welch_p=2*t.sf(abs(x-y)/se,df),pooled_p=2*t.sf(abs(x-y)/sp,a.n+c.n-2),
      lower_diff_after_removing_one_either=x-y-max(getattr(a,s)/sqrt(a.n),getattr(c,s)/sqrt(c.n)))
def tests():
    for i,j in [*pairs(),('Japan_history','Japan_other')]:
        for m,s in [('t','st'),('l','sl'),('u','su')]:
            yield dict(arm=i,vs=j,measure=m,**compare(arms[i],arms[j],m,s))
def joint():
    for m,s in [('t','st'),('l','sl'),('u','su')]:
        f,g=[compare(arms[i],arms[j],m,s) for i,j in list(pairs())[:2]]
        a,b=f['se']**2,g['se']**2;diff=f['delta']-g['delta']
        df=(a+b)**2/(a*a/f['df']+b*b/g['df'])
        cen=(b*f['delta']+a*g['delta'])/(a+b)
        v=a*b/(a+b)
        yield dict(outcome=m,italy_minus_japan=diff,low=diff-t.ppf(.975,df)*sqrt(a+b),
           high=diff+t.ppf(.975,df)*sqrt(a+b),p=2*t.sf(abs(diff)/sqrt(a+b),df),
           common_if_comparable=cen,normal_low=cen-1.96*sqrt(v),normal_high=cen+1.96*sqrt(v))
def independent_thresholds():
    # Moment-matched lognormal scenarios using printed sample SDs as plug-in population SDs.
    for k,g in arms.items():
        for cutoff in [120,138]:
            a=log(1+(g.st/g.t)**2);b=log(1+(g.sl/g.l)**2)
            u=log(g.t*g.l)-(a+b)/2
            # q is estimated covariance on the log scale only if the model is correct.
            for tag,q in [('independent',0.),('match_product',log(g.u/(g.t*g.l)))]:
                z=sqrt(a+b+2*q)
                mu=exp(u+.5*z*z)
                yield dict(arm=k,model=tag,cutoff=cutoff,mean=mu,median=exp(u),sd=mu*sqrt(exp(z*z)-1),
                           correlation_log=q/sqrt(a*b),probability=norm.sf((log(cutoff)-u)/z))
if __name__=='__main__':
    for n,rows in [('within',profile),('means',diffs),('tests',tests),('cross',joint),('lognormal',independent_thresholds)]:
        put(n,rows())
