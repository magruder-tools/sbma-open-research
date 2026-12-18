"""B08a. Aggregate arithmetic only, Python 3.9+. No participant histories.
Input percentages from Lee et al., Figures 1-2 and corresponding results.
"""
from fractions import Fraction as Fr
from math import ceil
from itertools import product
from pathlib import Path
import csv
outdir=Path(__file__).resolve().parents[1]/'results'
outdir.mkdir(exist_ok=True)
def export(name,rows):
    with (outdir/(name+'.csv')).open('w',newline='') as out:
        w=csv.DictWriter(out,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        for row in rows:
            w.writerow({k:format(float(v),'.10g') if isinstance(v,(float,Fr)) else v for k,v in row.items()})

def matching(pct,n):
    # Text and graphics use one decimal, with occasional suppressed trailing zeros.
    valid=[i for i in range(n+1) if abs(Fr(100*i,n)-Fr(str(pct)))<=Fr(1,20)]
    if len(valid)!=1: raise ValueError((pct,n,valid))
    return valid[0]

people=61
fany,nany=55,51
cap=3
N=153
assert cap*nany==N
fonly=fany-nany     # no non-faller reported near-falls
limit=cap*fonly
source=[]
def domain(name,pattern,den=N):
    d={}
    for cat,pct in pattern.items():
        d[cat]=matching(pct,den)
        source.append(dict(domain=name,category=cat,reported_percent=pct,
                           denominator=den,compatible_count=d[cat]))
    return d
F=domain('Figure 1c fall label',dict(weakness=44.4,balance=17.0,tripping=18.3,fatigue=11.1,surface=3.9,footwear=2.6,concentration=2.6))
A=domain('Figure 2c near-fall label',dict(weakness=24.8,balance=35.3,tripping=22.2,fatigue=6.5,surface=7.2,footwear=1.3,concentration=2.0,sensation=.7))
FAct=domain('Figure 1d fall activity',dict(walking=49.7,reaching_bending=17.6,turning=14.4,transfers=7.2,steps=5.2,carrying=2.6,self_care=2.6,sports_exercise=.7))
AAct=domain('Figure 2b near-fall activity',dict(walking=32.0,reaching=5.2,turning=5.9,transfers=7.2,steps=7.2,carrying=9.2,standing=7.8,sports_gardening=7.2,showering=5.2,cleaning=3.9,shopping=2.0))
inj=domain('Figure 1b injury',dict(none=45.1,bruise=38.6,sprain_strain=14.4,fracture=2.0))
freq=domain('Figure 1a frequency',dict(daily=1.6,weekly=18.0,monthly=49.2,twice_year=18.0,annual=3.3,none=9.8),people)
nfreq=domain('Figure 2a frequency',dict(daily=4.9,weekly=47.5,monthly=14.8,twice_year=4.9,annual=11.5),people)
strategies=domain('Figure 2d recovery',dict(stable_surface=30.1,regained=21.6,aid=19.6,another_person=8.5,controlled_descent=6.5,unclassified=9.8,no_recall=3.9))
for t in F,A,FAct,inj,strategies:assert sum(t.values())==N
# Figure 2b and associated prose sum to 142 under their stated denominator.
# Keep the unaccounted-for records separate. Base coarse activity analysis
# treats them as outside the selected set, followed by 0-11 sensitivity.
unallocated=N-sum(AAct.values())
assert unallocated==11
AAct['unspecified']=unallocated
source.append(dict(domain='Figure 2b computed residual',category='unspecified_if_exclusive',
                   reported_percent='',denominator=N,compatible_count=unallocated))
assert sum(freq.values())==people and sum(nfreq.values())==nany
assert sum(freq[x] for x in ('daily','weekly','monthly'))==42
assert 1*17+2*22+3*3+1*10+2*2==N-inj['none']==84
assert 17+22+3+10+2==54
assert F['weakness']==68 and F['balance']==26 and A['weakness']==38 and A['balance']==54
export('source_counts',source)

# Equal-person shares among people describing both. With z missing all fall
# descriptions despite reporting a fall, the paired sample is nany-z.
# At least 54 of 55 fallers gave an injury detail, so z <= 1.
bounds=[]
for z in [0,1]:
    D=N-cap*z
    for key in ('weakness','balance','tripping','fatigue'):
        f,a=F[key],A[key]
        # At most limit falls belong to fall-only participants. The
        # co-reporters therefore have at most limit-cap*z empty slots.
        flo=max(0,f-limit)
        fhi=min(D,f+limit-cap*z)
        alo=max(0,a-cap*z)
        ahi=min(a,D)
        bounds.append(dict(dual_reporting_people=nany-z,label=key,
            fall_mean_percent_min=100*Fr(flo,D),fall_mean_percent_max=100*Fr(fhi,D),
            near_mean_percent_min=100*Fr(alo,D),near_mean_percent_max=100*Fr(ahi,D),
            min_fall_minus_near_pp=100*Fr(flo-ahi,D),max_fall_minus_near_pp=100*Fr(fhi-alo,D),
            min_count_people_with_higher_fall_share=ceil(max(0,flo-ahi)/cap),
            min_count_people_with_higher_near_share=ceil(max(0,alo-fhi)/cap)))
export('equal_person_bounds',bounds)

# Exposure restrictions are conditional. Frequency categories need not be
# literal event counters. Never use these bounds as estimated rates.
frequent=42
extra_infrequent=N-frequent*cap
low_monthly=frequent*12+extra_infrequent
low_literal=freq['daily']*365+freq['weekly']*52+freq['monthly']*12+extra_infrequent
annual_reweight=nfreq['annual']*(cap-1)
semiannual_reweight=annual_reweight+nfreq['twice_year']*(cap-2)
coverage=[]
for case,total in [('monthly minimum for frequent group',low_monthly),('literal calendar minima for frequent group',low_literal)]:
    coverage.append(dict(assumption=case,min_infrequent_records=extra_infrequent,
        min_total_events=total,max_percent_described=100*Fr(N,total)))
export('coverage_if_literal',coverage)
tipping=[]
for k in (0,annual_reweight,16,semiannual_reweight,18):
    tipping.append(dict(max_near_label_changes=k,
        min_weakness_fall_minus_near_pp=100*Fr(F['weakness']-limit-A['weakness']-k,N),
        min_balance_near_minus_fall_pp=100*Fr(A['balance']-F['balance']-limit-k,N)))
export('sensitivity_to_labels',tipping)
assert (low_monthly,low_literal,annual_reweight,semiannual_reweight)==(531,1324,14,17)

# Coarsen differing activity taxonomies before taking total variation.
def harmonize(d):
    named=['walking','turning','transfers','steps','carrying']
    t={k:d[k] for k in named}
    t['reaching_or_bending']=d.get('reaching',d.get('reaching_bending'))
    t['other']=sum(d.values())-sum(t.values())
    return t
lf,ln=harmonize(FAct),harmonize(AAct)
selection=[c for c in lf if lf[c]>ln[c]] # selected after inspecting percentages
f1=sum(lf[k] for k in selection)
n1=sum(ln[k] for k in selection)
f2=N-f1
n2=N-n1
delta=f1-n1
assert (f1,n1,delta)==(125,66,59)
assert 2*delta==sum(abs(lf[k]-ln[k]) for k in lf)
export('activity', [dict(harmonized_label=k,fall=lf[k],near=ln[k],higher_share_in_falls=k in selection) for k in lf])

# A context-only probability model. For any single label with counts f,a,
# solve f=f1*p1+f2*p2 and a=n1*p1+n2*p2.
def solve(f,a):
    change=Fr(f-a,delta)
    p2=(a-n1*change)/N
    p1=p2+change
    assert p1*f1+p2*f2==f and p1*n1+p2*n2==a
    assert 0<=p1<=1 and 0<=p2<=1
    return p1,p2
qW=solve(68,38)
qB=solve(26,54)
qO=solve(59,61)
assert all(sum(x)==1 for x in zip(qW,qB,qO))
export('activity_only_example',[dict(label=k,probability_in_selected=q[0],
        probability_in_other=q[1],minimum_range_for_exact_marginal_fit=abs(q[0]-q[1]))
        for k,q in [('weakness',qW),('balance',qB),('other',qO)]])

# Integer compatibility witness using the observed margins. Both label
# differences go in the opposite direction in each of two activity groups.
# Search the four free cell counts. Each row describes a possible aggregate
# table, never recovered observations. Export only one aggregate witness.
def alternatives(Ftotal,Atotal):
    # possible counts within selected activities
    return product(range(max(0,Ftotal-f2),min(f1,Ftotal)+1),range(max(0,Atotal-n2),min(n1,Atotal)+1))
weak=[(x,y) for x,y in alternatives(68,38) if x*n1<y*f1 and (68-x)*n2<(38-y)*f2]
bal=[(x,y) for x,y in alternatives(26,54) if x*n1>y*f1 and (26-x)*n2>(54-y)*f2]
compatible=[]
for (u,v),(x,y) in product(weak,bal):
    if 0<=f1-u-x<=59 and 0<=n1-v-y<=61:compatible.append((u,v,x,y))
assert len(compatible)==56 and {u for u,_,_,_ in compatible}=={68}
assert (68,36,10,5) in compatible
witness=[('selected','fall',125,68,10),('selected','near',66,36,5),
         ('other','fall',28,0,16),('other','near',87,2,49)]
export('possible_reversal',[dict(activity_context=c,record=r,total=t,weakness=w,
    balance=b,remaining_labels=t-w-b,weakness_pct=100*Fr(w,t),balance_pct=100*Fr(b,t))
    for c,r,t,w,b in witness])
# A walking-only stratification cannot fit as large a shift for either label.
assert lf['walking']-ln['walking']==27 < min(68-38,54-26)
def sensitivity(k):
    y=n1+k
    other=N-y
    def q(f,a):
        diff=Fr(f-a,f1-y)
        base=(a-y*diff)/N
        return base+diff,base
    qs=[q(f,a) for f,a in [(68,38),(26,54),(59,61)]]
    ok=all(0<=v<=1 for pair in qs for v in pair)
    # Integer reversal with both labels reversed in both contexts.
    wc=[(a,b) for a,b in alternatives(68,38) if a*y<b*f1 and (68-a)*other<(38-b)*f2]
    bc=[(a,b) for a,b in alternatives(26,54) if a*y>b*f1 and (26-a)*other>(54-b)*f2]
    total=sum(0<=f1-u-x<=59 and 0<=y-v-z<=61 for (u,v),(x,z) in product(wc,bc))
    return dict(extra_near_in_selected=k,near_selected=y,near_other=other,
         probability_model_admissible=ok,implied_other_weakness=qs[0][1],
         strict_integer_reversals=total)
# Near totals of each target are below n1,n2 for k=0..11, so using the same
# ranges in alternatives() covers all possible counts.
sens=[sensitivity(k) for k in range(unallocated+1)]
assert all(r['probability_model_admissible']==(r['extra_near_in_selected']<=3) for r in sens)
export('sensitivity_to_activity',sens)
print('Verified published and residual counts. Wrote eight aggregate CSVs.')
