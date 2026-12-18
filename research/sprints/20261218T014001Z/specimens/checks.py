"""Aggregate source checks for P46–P49. No new network requests."""
from csv import DictReader
from itertools import product
from math import atanh, comb, sqrt, tanh
from pathlib import Path

import numpy as np
from scipy.stats import norm, t, ttest_ind_from_stats

from design import HERE, write
from moments import allowed


def welch_check():
    # ± treated as sample SD, n = 33,32 at baseline. Independent two-sided t tests.
    # Even relaxing df to infinity and maximizing |t| gives p >= this lower bound.
    for pooled in [False,True]:
        def test(m,s,h,v):
            return ttest_ind_from_stats(m,s,33,h,v,32,equal_var=pooled)
        central = test(11.8,6.2,9.7,2.5)
        corners = [test(*(x+y for x,y in zip([11.8,6.2,9.7,2.5],z)))
                   for z in product([-.05,.05],repeat=4)]
        tmax = max(abs(c.statistic) for c in corners)
        yield dict(test="pooled_t" if pooled else "Welch_t",
                   t=round(central.statistic,8), two_sided_p=round(central.pvalue,8),
                   smallest_p_among_corners=round(min(c.pvalue for c in corners),8),
                   t_upper=round(tmax,8), p_lower_using_normal=round(2*norm.sf(tmax),8))


def exact_u(m,n,u):
    # Count group-label arrangements with at most u inversions using
    # q-binomial coefficients, truncated at degree u. No ties assumed.
    coeff = [1]+[0]*u
    for j in range(1,n+1):
        for i in range(u,m+j-1,-1):
            coeff[i] -= coeff[i-m-j]
        for i in range(j,u+1):
            coeff[i] += coeff[i-j]
    return min(1,2*sum(coeff)/comb(m+n,n))


def u_check():
    for m in range(96,100):
        for n in range(26,31):
            z = (883+.5-m*n/2)/sqrt(m*n*(m+n+1)/12)
            yield dict(ALS_n=m,control_n=n,assumed_U=883,
                       exact_two_sided_no_ties=round(exact_u(m,n,883),9),
                       normal_two_sided_with_continuity_no_ties=round(2*norm.cdf(z),9))


def r_check():
    # Compatibility under a working large-sample approximation only.
    # Use the more precise signed r in the age supplement.
    inputs = [
        ("control_age_raw","0.0816","0.680","-0.311","0.451"),
        ("control_age_creatinine","0.125","0.526","-0.2708","0.4849"),
        ("ALS_age_raw","-0.0322","0.757","-0.238","0.176"),
        ("ALS_age_creatinine","0.165","0.107","-0.0417","0.358"),
        ("ALS_progression_raw","0.269","0.0114","0.0564","0.458"),
        ("ALS_progression_creatinine","0.383","0.0002","0.182","0.554"),
        ("ALS_progression_osmolality","0.295","0.006","0.082","0.482")]
    def radius(text):
        return .5 * 10**(-len(text.partition(".")[2]))
    def rg(text):
        return float(text)-radius(text),float(text)+radius(text)
    for name,r,p,l,u in inputs:
        n = np.arange(8,141)
        # t inverse and monotonic Fisher z limits. Accept if all
        # four printed rounding intervals have at least one common r.
        def p_to_r(prob):
            a=t.isf(prob/2,n-2)
            return a/np.sqrt(n-2+a*a)
        plo,phi = rg(p)
        if float(r)>0:
            a,b = p_to_r(phi),p_to_r(plo)
        else:
            a,b = -p_to_r(plo),-p_to_r(phi)
        low = np.maximum(a,rg(r)[0])
        high = np.minimum(b,rg(r)[1])
        match_p = n[low<=high]
        g = norm.ppf(.975)*np.sqrt(1.06/(n-3))
        for item,z in [(l,-g),(u,g)]:
            low = np.maximum(low,np.tanh(atanh(rg(item)[0])-z))
            high = np.minimum(high,np.tanh(atanh(rg(item)[1])-z))
        match_all=n[low<=high]
        yield dict(result=name,r=r,p=p,ci_lower=l,ci_upper=u,
                   compatible_n_p="|".join(map(str,match_p)),
                   compatible_n_p_and_CI="|".join(map(str,match_all)),
                   two_sided_t_p_at_n24=round(2*t.sf(abs(float(r))*sqrt(22/(1-float(r)**2)),22),7))


def ukb():
    from scipy.stats import hypergeom
    # Illustrative random subset and carrier-neutral loss. Not an empirical count.
    full=181107
    ncall=46
    m=14353
    q=hypergeom(full,ncall,m)
    trio=[163955,160958,161052]
    p=168554
    yield dict(WES_men=full,calls_WES_38plus=ncall,illustrative_protein_subset=m,
               expected_calls_if_random=round(q.mean(),5),
               chance_zero_if_random=round(q.pmf(0),6),
               lower_95_prediction=int(q.ppf(.025)),upper_95_prediction=int(q.ppf(.975)),
               separate_PheWAS_group=p,any_visit_chemistry_lower=sum(trio)-2*p,
               any_visit_chemistry_upper=min(trio))


def main():
    write("thesis_check",welch_check())
    write("ALS_U_check",u_check())
    write("ALS_r_check",r_check())
    write("UKB_sensitivity",ukb())
    screened=list(DictReader((HERE/"registry_screen.csv").open()))
    assert len(screened)==len(set(x['nct'] for x in screened))==34
    assert sum(x["search"].startswith("all") for x in screened)==29
    assert sum(x["search"]=="all_and_condition" for x in screened)==20
    data=list(DictReader((HERE/"moment_inputs.csv").open()))
    for row in data:
        if int(row["baseline_n"])==203:
            assert allowed(row,"male")==[112]
            assert allowed(row,"C9pos")==[20]
        else:
            assert allowed(row,"male")==list(range(90,99))
            assert allowed(row,"male",scale=2)==list(range(85,104))
            # Separate integer calculation uses means alone, in cents.
            assert [b for b in range(69,113)
                    if abs(160*554-(160-b)*534-b*568)<=160]==allowed(row,"male")
    print("Checks passed.")


if __name__=="__main__":
    main()
