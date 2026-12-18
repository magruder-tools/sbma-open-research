"""Public aggregates only. Python 3.9+ (standard library).
Input citations and assumptions in ../README.md. No subject-level reconstruction.
"""
import csv
from math import comb, erfc, sqrt, log, log1p
from statistics import NormalDist
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / 'results'
OUT.mkdir(exist_ok=True)
def save(file, rows):
    with (OUT / (file + '.csv')).open('w', newline='') as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k: format(v, '.10g') if isinstance(v,float) else v for k,v in row.items()})

# Jerg 2013, Table 2 printed p16. Group mean, SD, number with reported diabetes.
# The more permissive population convention is included because SAS settings
# and exact underlying precision are not documented.
n=53
K=(475.2,81.0,7)
E=(522.6,114.5,1)
def endpoint(group, sign, ddof, rounding, quartiles=None):
    m,s,d=group
    m+=sign*rounding
    s+=rounding
    q=n-d
    r=s*sqrt((n-ddof)*d/(n*q))
    if quartiles is None:
        return m+sign*r
    # Figure 1 sensitivity. If both tail counts >=13, each retained tail
    # contains at least 13-d items, even after arbitrary removals.
    # Forced within SS is conservative, as we do not force mean balance.
    a,b=quartiles
    assert a<b
    def excess(t):
        x=m+sign*t
        tail_ss=(13-d)*(max(0,x-a)**2+max(0,b-x)**2)
        return tail_ss+n*q*t**2/d-(n-ddof)*s*s
    # Convex constraint. The feasible t interval includes zero.
    assert excess(0)<=0
    left,right=0,r
    for _ in range(70):
        mid=(left+right)/2
        if excess(mid)<=0:
            left=mid
        else:
            right=mid
    return m+sign*right

rows=[]
for ddof in (1,0):
    for rounding in (0,.05):
        for mode,ak,ae in (
          ('Table 2',None,None),
          ('Table 2 + Figure 1 loose quartiles',(430,500),(440,560)),
          ('Table 2 + Figure 1 full plotting range',None,None)):
            kmax=endpoint(K,1,ddof,rounding,ak)
            emin=endpoint(E,-1,ddof,rounding,ae)
            if 'range' in mode:
                kmax=min(kmax,(n*(K[0]+rounding)-K[2]*300)/(n-K[2]))
                emin=max(emin,(n*(E[0]-rounding)-E[2]*900)/(n-E[2]))
            rows.append(dict(source_assumption=mode,ddof=ddof,rounding_radius=rounding,
                             max_retained_SBMA=kmax,min_retained_EMIL=emin,
                             min_difference_EMIL_minus_SBMA=emin-kmax))
save('subgroup_bounds',rows)
assert rows[3]['min_difference_EMIL_minus_SBMA']>0
assert rows[9]['min_difference_EMIL_minus_SBMA']<0<rows[10]['min_difference_EMIL_minus_SBMA']

kmax=endpoint(K,1,0,.05)
emin=endpoint(E,-1,0,.05)
def scalar(name,value):
    return dict(diagnostic=name,value=value)
diagnostics=[
  scalar('full mean EMIL minus SBMA in ng per mL',E[0]-K[0]),
  scalar('SBMA percent difference relative to EMIL mean',100*(K[0]/E[0]-1)),
  scalar('uniform EMIL percent elevation over SBMA needed for gap',100*(E[0]/K[0]-1)),
  scalar('population SD reversal threshold maximum omitted SBMA mean',(n*(K[0]+.05)-(n-K[2])*emin)/K[2]),
  scalar('population SD reversal threshold minimum omitted EMIL mean',(n*(E[0]-.05)-(n-E[2])*kmax)/E[2]),
  scalar('mean required among 24 omitted SBMA to match EMIL',(77*E[0]-53*K[0])/24),
  scalar('mean required among 984 omitted EMIL men to match SBMA',(1037*K[0]-53*E[0])/984)]
# Table 2 checks on categorical counts
weights=[comb(n,i)*comb(n,8-i) for i in range(9)]
fisher=sum(x for x in weights if x<=weights[7])/sum(weights)
pearson=sum((x-9)**2/9+(x-9)**2/44 for x in (5,13))
diagnostics += [scalar('diabetes two-sided Fisher',fisher),scalar('smoking Pearson p',erfc(sqrt(pearson/2)))]
assert round(fisher,4)==.0601 and round(erfc(sqrt(pearson/2)),4)==.0385

# Tables 2-4. If identical complete observations, simple and full OLS with
# intercept and indicator coding, the difference in covariate means times
# the full slopes bridges the coefficients on any common outcome scale.
adj=-.09300
gap=(56.1-41.1)*.00110+(25.7-25.8)*(-.00896)+(7-1)/53*(-.09265)+(5-13)/53*(-.00948)
raw=-.08459
ln_ratio=log(K[0]/E[0])
ln_approx=ln_ratio-.5*(log1p((K[1]/K[0])**2)-log1p((E[1]/E[0])**2))
diagnostics += [
 scalar('printed unadjusted study coefficient',raw),
 scalar('printed adjusted study coefficient',adj),
 scalar('conditional mean shift times covariate slopes',gap),
 scalar('unadjusted coefficient from OLS bridge',adj+gap),
 scalar('bridge residual predicted minus printed',adj+gap-raw),
 scalar('natural log ratio of mean concentrations',ln_ratio),
 scalar('illustrative lognormal moment log mean difference',ln_approx)]
# Human free CML, Helou sections 3.2.2 and 3.2.3, and PubChem CID 123800.
# Pure mass equivalence only. The Ulm immunological scale used a different
# calibrator and no cross-assay response factor has been established.
mw=204.22
rise=(71.9-61.6)*mw/1000
contrast=E[0]-K[0]
diagnostics += [
 scalar('free CML mass equivalents fasting ng per mL',61.6*mw/1000),
 scalar('free CML mass equivalents mean peak ng per mL',71.9*mw/1000),
 scalar('free CML mass equivalents rise ng per mL',rise),
 scalar('rise as percent of Ulm epitope contrast at unit mass response',100*rise/contrast),
 scalar('Ulm contrast divided by free mass rise',contrast/rise),
 scalar('free CML nM rise needed at unit mass response',1000*contrast/mw)]
save('diagnostics',diagnostics)

# Rank orientation matters. U counts pairs with SBMA lower, half credit ties.
# Table 2 shows only a two-sided p, not the sign. No assumptions here are
# needed for the mean bounds above. Test p assumed rounded to nearest .0001.
N=2*n
pairs=n*n
retained=(n-K[2])*(n-E[2])
lost=pairs-retained
center=pairs/2
def sd(M):
    return sqrt(pairs/12*(N+1-(M*M-1)/(N-1)))
def normp(U,cc=0):
    return erfc((abs(U-center)-cc)/sd(1)/sqrt(2))
possible=[u for u in range(1405,pairs+1) if round(normp(u),4)==.0268]
assert possible==[1755]
# Exact no-ties Wilcoxon via Gaussian binomial coefficient recurrence.
# Coefficient sequence of prod_{i=1}^n (1-q^{n+i})/(1-q^i).
counts=[1]+[0]*pairs
for i in range(1,n+1):
    for j in range(pairs,n+i-1,-1):
        counts[j]-=counts[j-(n+i)]
    for j in range(i,pairs+1):
        counts[j]+=counts[j-i]
assert sum(counts)==comb(N,n) and counts==counts[::-1] and min(counts)>0
p_exact=lambda u: 2*sum(counts[u:])/comb(N,n)
compat=[]
for label,pfun in [('Gaussian',normp),('Gaussian with continuity correction',lambda u:normp(u,.5)),('exact',p_exact)]:
    near=min(range(1405,pairs+1), key=lambda u:abs(pfun(u)-.0268))
    compat.append(dict(test_no_ties=label,nearest_U_if_SBMA_lower=near,
                       nearest_two_sided_p=pfun(near),passes_rounding=(round(pfun(near),4)==.0268),
                       percent_favorable=100*near/pairs,
                       min_percent_after_deletion=100*(near-lost)/retained))
save('rank_compatibility',compat)
# With tie blocks of size at most M, sum_i(t_i^3-t_i) <= N*(M^2-1).
# Lower bound on |U-center| under Gaussian p, with or without conventional
# continuity correction. Favorable sign is conditional unless supported by boxes.
z=NormalDist().inv_cdf(1-.02685/2)
# If the boxes are standard quartiles, Q1K < Q1E and Q3K < medianE:
# first 13 K are strictly below highest 39 E and next 26 K strictly
# below highest 26 E. These two sets of pairs are disjoint.
box_floor=13*39+26*26
ties=[]
for M in (1,10,20,40,54,60,66,75,80,85,90):
    diff_min=z*sd(M)
    ties.append(dict(maximum_block=M,min_SD_U=sd(M),min_abs_shift=diff_min,
        max_U_for_adverse_sign=center-diff_min,
        quartile_order_forces_favorable_sign=(center-diff_min<box_floor),
        min_percent_after_deletion_given_favorable_sign=100*(center+diff_min-lost)/retained))
save('rank_sensitivity',ties)

# Semba BLSA Table 2 Model 3, serum CML slope and confidence limits per
# stated SD, and serum median. Kawase Table 4 values in kg per table.
# These are separate models. Never sum the predicted differences.
bmedian=2.26
observed=100*(K[0]/E[0]-1)
fat=[]
for region,delta,sdkg,slope,steep,shallow in [
 ('total',18.75-15.47,10.1,-.17,-.24,-.10),
 ('post hoc total rescaled by German group mean weights',18.75/63.6*82.6-15.47/72.2*82.1,10.1,-.17,-.24,-.10),
 ('post hoc total rescaled by German height and Japanese FMI gap',(6.52-5.21)*1.8**2,10.1,-.17,-.24,-.10),
 ('trunk',8.87-7.75,5.8,-.17,-.25,-.10),
 ('appendicular',2.38+6.48-1.92-4.75,5.5,-.13,-.20,-.05)]:
    def pct(rate):
        return 100*(delta/sdkg)*rate/bmedian
    fat.append(dict(region=region,scenario_fat_delta_kg=delta,BLSA_SD_kg=sdkg,
        BLSA_slope=slope,BLSA_median=bmedian,
        hypothetical_percent_of_median=pct(slope),steep_limit_percent=pct(steep),
        shallow_limit_percent=pct(shallow),
        observed_percent_of_EMIL_mean=observed,
        hypothetical_fraction_of_gap=pct(slope)/observed,
        delta_kg_needed_for_full_gap=(observed/100)*bmedian*sdkg/slope))
save('fat_scenarios',fat)

# Fasting time scenario. 2002 EMIL male source subset, PMC3903037 Table 2.
# Crossover serum CML marginal medians, PMC4711361 Table 4. No claim of
# matching assay, meal, duration or person-level meal response distribution.
f=68/569
g=(68+394)/569
needed=(E[0]/K[0]-1)
meals=[]
for label,m0,m3 in [('high fat',463,578),('low fat',535,495)]:
    assumed=m3/m0-1
    meals.append(dict(scenario=label,assumed_3h_percent=100*assumed,
        estimated_1to4h_fraction_in_other_EMIL_subset=f,
        hypothetical_EMIL_percent_if_only_short_fast_group_shifted=100*f*assumed,
        affected_fraction_required_if_all_others_unaffected=(needed/assumed if assumed>0 else 'opposite sign'),
        percent_elevation_needed_among_all_le8h_if_others_unaffected=100*needed/g))
save('timing_scenarios',meals)
print('All arithmetic checks passed. Rebuilt six aggregate tables.')
