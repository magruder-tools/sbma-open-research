"""P50d-f. Only aggregate constraints from the Northern Ireland serum paper."""
from math import sqrt, comb
from itertools import product
from pathlib import Path
import csv
import numpy as np
from scipy.stats import f,t,beta

# Table 3. n, mean and sample SD of NfL, mean and SD of NFH, all pg/mL.
# Abbreviations match the paper. No extraction of single observations.
tab={'ALS':(34,369.9,232.4,62.6,75.4),
     'PMA':(8,176.5,153.5,42.6,54.4),
     'PLS':(5,154.5,102.5,72.3,105.9),
     'Neuropathy':(6,79.9,46.9,39.1,35.8),
     'Myopathy':(8,106.6,59.9,35.1,38.9),
     'MG':(2,18.8,1.7,1.0,1.2),
     'PD':(6,102.7,83.0,26.3,32.9),
     'SBMA':(5,29.4,7.6,4.3,2.7),
     'SMA':(7,23.9,16.8,11.9,17.6)}
mnd=['ALS','PMA','PLS']
dc=list(tab)[3:]
lower=['PMA','SMA','SBMA','Neuropathy']
dest=Path(__file__).resolve().parent


def add(metric,value):
    checks.append({'check':metric,'result':float(f'{value:.10g}')})


def values(names,h=0):
    a=np.array([tab[k] for k in names])
    return a[:,[0,1+2*h,2+2*h]].T


def pool(n,y,s):
    mean=n @ y/n.sum()
    sd=sqrt(((n-1) @ (s*s)+n @ ((y-mean)**2))/(n.sum()-1))
    return mean,sd


def welch(n,y,s):
    w=n/s**2
    k=len(n)
    mean=w @ y/w.sum()
    g=np.sum((1-w/w.sum())**2/(n-1))/(k*k-1)
    F=(w @ ((y-mean)**2))/(k-1)/(1+2*(k-2)*g)
    df=1/(3*g)
    return F,df,f.sf(F,k-1,df)


def upper(n,y,s):
    return y+s*(n-1)/sqrt(n)


def panel():
    for names,label,targets in [(mnd,'mnd',[(314,227.1),(60.3,74.7)]),
                                (dc,'disease_controls',[(67.7,59.9),(22.9,30.5)])]:
        for h,target in enumerate(targets):
            key=label+('_NFH' if h else '_NfL')
            n,y,s=values(names,h)
            mean,sd=pool(n,y,s)
            add(key+'_recombined_mean',mean)
            add(key+'_recombined_sd',sd)
            # Test explicit perturbations inside displayed one-decimal rounding bins.
            found=any(np.max(np.abs(np.array(pool(n,y+x,s+z))-target))<.05
                      for x,z in product(np.linspace(-.049,.049,21),repeat=2))
            add(key+'_common_shifts_can_match',int(found))
    for h,v in enumerate(['NfL','NFH']):
        F,df,p=welch(*values(lower,h))
        add(v+'_Welch_F',F)
        add(v+'_Welch_denom_df',df)
        add(v+'_Welch_P',p)
    # Focal comparison, mean difference and unadjusted Welch test
    n,y,s=values(['PMA','SBMA'])
    F,df,p=welch(n,y,s)
    gap=y[0]-y[1]
    spread=sqrt((n-1) @ (s*s)/(n.sum()-2))
    half=t.ppf(.975,df)*sqrt(np.sum(s*s/n))
    for k,v in [('difference',gap),('pooled_sd_gap',gap/spread),
                ('unadjusted_t',sqrt(F)),('unadjusted_df',df),('unadjusted_p',p),
                ('unadjusted_low',gap-half),('unadjusted_high',gap+half),
                ('variance_ratio',s[0]**2/s[1]**2)]:
        add('PMA_SBMA_NfL_'+k,v)


def bounds():
    n0,y0,s0,_,_=tab['SBMA']
    n1,y1,s1,_,_=tab['PMA']
    M=upper(n0,y0+.05,s0+.05)
    assert M<43.2
    add('SBMA_rounded_sample_SD_upper',M)
    add('SBMA_rounded_population_SD_upper',y0+.05+(s0+.05)*sqrt(n0-1))
    add('SBMA_rounded_SE_instead_upper',y0+.05+(s0+.05)*(n0-1))
    # If k observations fall at or below M, the minimal SD arrangement
    # puts them at M, with the remaining observations all equal.
    q=[k for k in range(n1) if k*n1/(n1-k)*(y1-.05-M)**2 <= (n1-1)*(s1+.05)**2]
    add('PMA_min_strictly_above_SBMA_ceiling_from_moments', n1-max(q))
    add('case_control_pairs',n0*n1)
    add('doubled_one_tail_exchangeability',2/comb(n0+n1,n0))
    # A rank sensitivity check, computed from counts of positions only.
    # Number of permutations with U <= j in a 5 vs 8 design.
    from itertools import combinations
    u=np.array([sum(z)-n0*(n0-1)//2 for z in combinations(range(n0+n1),n0)])
    for j in (0,1,2,3,4,5,8):
        add(f'doubled_tail_at_{j}_reversed_pairs',2*(u<=j).mean())
    # Disjoint matching limits. See note for the sharp null example.
    for a in (.05,.025,.05/6,.05/12):
        add(f'all_ordered_lower_alpha_{a:.6g}',a**(1/min(n0,n1)))
    add('mistaken_40_independent_lower_alpha_0.05',.05**(1/(n0*n1)))


def counts():
    # Section 3.3. Cohort size and rounded percentages under simple empirical ROC.
    for name,n,v in [('MND100_3',47,83.),('controls100_3',67,86.6),
                     ('ALS130_3',34,88.2),('PMA_PLS130_3',13,69.2)]:
        k,=[q for q in range(n+1) if abs(q*100/n-v)<.05000001]
        add(name+'_correct',k)
    # Study-specific threshold 100.3. Figure count bracket only.
    cand=[(a,b,39-a-b) for a in range(30,35) for b in range(3,6)
          if 0<=39-a-b<=5]
    for j,key in enumerate(['ALS','PMA','PLS']):
        add(key+'_100_3_feasible_min',min(r[j] for r in cand))
        add(key+'_100_3_feasible_max',max(r[j] for r in cand))
    for k in [3,5]:
        add(f'PMA_{k}_nominal_low',beta.ppf(.025,k,9-k))
        add(f'PMA_{k}_nominal_high',beta.ppf(.975,k+1,8-k))
    add('SBMA_5_of_5_nominal_low',.025**.2)


if __name__=='__main__':
    checks=[]
    panel()
    bounds()
    counts()
    with (dest/'numbers.csv').open('w',newline='') as out:
        writer=csv.DictWriter(out,fieldnames=['check','result'])
        writer.writeheader()
        writer.writerows(checks)
