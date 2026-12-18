"""Conditional reanalysis of published arm and fall-status margins. No individual rows."""
import csv
from itertools import product
from math import sqrt,ceil,floor
from pathlib import Path
from scipy.stats import t
P=Path(__file__).resolve().parent
N,A,F=50,24,18
F_IN_A=7
CAA=A*(N-A)/N
CFF=F*(N-F)/N
def write(name,header,rows):
    with (P/name).open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(header.split())
        for row in rows:
            w.writerow([round(float(x),6) if isinstance(x,float) else x for x in row])

def radius(x):return .5*10**(-len(x.split('.')[1]))
def limits(x):return [float(x)-radius(x),float(x)+radius(x)]
def pooled(n,values):
    m,s,r,u=values
    avg=(n*m+(N-n)*r)/N
    var=((n-1)*s*s+(N-n-1)*u*u+n*(N-n)*(m-r)**2/N)/(N-1)
    return avg,sqrt(var)

def pool_bounds(n,values):
    # Mean difference may attain 0 inside the bins.
    x,y,z,w=map(limits,values)
    corners=[pooled(n,c) for c in product(x,y,z,w)]
    if max(x[0],z[0])<=min(x[1],z[1]):
        corners.append(pooled(n,(max(x[0],z[0]),y[0],max(x[0],z[0]),w[0])))
    return [(min(a),max(a)) for a in zip(*corners)]

def integer_moments(n,m,s):
    lo,hi=limits(m)
    a,b=limits(s)
    options=set()
    for x in range(ceil(lo*n-1e-9),floor(hi*n+1e-9)+1):
        for q in range(ceil(a*a*(n-1)+x*x/n-1e-9),floor(b*b*(n-1)+x*x/n+1e-9)+1):
            if (x-q)%2==0:options.add((x,q))
    return options

def combined(n,v):
    a=integer_moments(n,*v[:2])
    b=integer_moments(N-n,*v[2:])
    return {(x+z,y+w) for x,y in a for z,w in b}

def diff(values):return float(values[0])-float(values[2])
def drange(v):return [x-y for x,y in product(limits(v[0]),limits(v[2]))]

def coefficient(dA,dF,k):
    cross=k-A*F/N
    return (CFF*dF-cross*dA)/(CFF-cross**2/CAA)
def nominal(dA,dF,k,sd):
    effect=coefficient(dA,dF,k)
    v=CFF-(k-A*F/N)**2/CAA
    rss=(N-1)*sd**2-CAA*dA*dA-v*effect**2
    half=t.ppf(.975,N-3)*sqrt(rss/(N-3)/v)
    return effect-half,effect+half

diagnostics=[]
adjusted=[]
with (P/'summaries.csv').open() as f:
    for row in csv.DictReader(f):
        values=list(row.values())
        key=values[0]
        arm,status=values[1:5],values[5:9]
        ap=pooled(A,list(map(float,arm)))
        fp=pooled(F,list(map(float,status)))
        ar=pool_bounds(A,arm)
        fr=pool_bounds(F,status)
        compat1,compat2=[max(x[0],y[0])<=min(x[1],y[1]) for x,y in zip(ar,fr)]
        match=''
        if key.startswith('AMAT'):
            match=len(combined(A,arm)&combined(F,status))
        diagnostics.append((key,*ap,*fp,*ar[0],*fr[0],*ar[1],*fr[1],int(compat1 and compat2),match))
        if key not in ('TUG_seconds','AMAT_endurance'):continue
        assert compat1 and compat2 and match!=0
        dA,dF=diff(arm),diff(status)
        central=coefficient(dA,dF,F_IN_A)
        # Outer envelopes allow all mean-bin extrema, even incompatible combinations.
        any_bin=list(product(drange(arm),drange(status)))
        trial=[coefficient(a,b,F_IN_A) for a,b in any_bin]
        any_split=[coefficient(a,b,k) for a,b in any_bin for k in range(F+1)]
        adjusted.append((key,dA,dF,central,*nominal(dA,dF,F_IN_A,fp[1]),
                         min(trial),max(trial),min(any_split),max(any_split)))
write('checks.csv','measure mean_arm sd_arm mean_by_fall sd_by_fall arm_m_lo arm_m_hi fall_m_lo fall_m_hi arm_sd_lo arm_sd_hi fall_sd_lo fall_sd_hi mean_and_sd_overlap common_integer_moment_pairs',diagnostics)
write('arm_adjustment.csv','measure arm_diff fall_diff adjusted_fall_diff working_low working_high min_rounding max_rounding min_any_split_and_rounding max_any_split_and_rounding',adjusted)

# Conditional TUG >8 classification. k of 18 fallers in the exercise arm.
# Among fallers and nonfallers, 12 were flagged in each group.
def feasible_status_counts(n,k,flagged):
    return range(max(0,k+flagged-n),min(k,flagged)+1)
def contrast(tp,fn,fp,tn):
    if not(tp+fp and fn+tn): return None
    return tp/(tp+fp)-fn/(fn+tn)
def arm_count_possible(n,k,mean,sd):
    # At least k_min must be above 8 if mean exceeds 8. The largest SD
    # and lowest mean in each bin make the necessary condition most lenient.
    d=limits(mean)[0]-8
    v=(n-1)*limits(sd)[1]**2/n
    return k/n>=d**2/(d**2+v)-1e-12

threshold=[]
for k in range(F+1):
    for use_sd in (False,True):
        vals=[]
        for x,y in product(feasible_status_counts(F,k,12),feasible_status_counts(N-F,A-k,12)):
            flagged=x+y
            if use_sd and not (arm_count_possible(A,flagged,'10.8','6.5') and
                               arm_count_possible(N-A,24-flagged,'9.5','3.2')):continue
            ca=flagged-A*24/N
            v=24*(N-24)/N-ca*ca/CAA
            if v<1e-9:continue
            adjusted=(12-F*24/N-ca*(k-A*F/N)/CAA)/v
            exercise=contrast(x,k-x,y,A-k-y)
            stretch=contrast(12-x,F-k-12+x,12-y,N-F-(A-k)-12+y)
            # Independent check by within-arm linear probability differences.
            # A group with constant test status has zero weight.
            weight1=flagged*(A-flagged)/A
            weight2=(24-flagged)*(N-A-24+flagged)/(N-A)
            direct=(weight1*(exercise or 0.)+weight2*(stretch or 0.))/(weight1+weight2)
            assert abs(direct-adjusted)<1e-10
            vals.append((adjusted,exercise,stretch))
        if vals:
            sums=[]
            for col in zip(*vals):
                ds=[x for x in col if x is not None]
                sums.extend([min(ds),max(ds)])
            threshold.append((k,use_sd,len(vals),*sums))
write('flag_sensitivity.csv','exercise_fallers use_sd_filter n_allocations common_diff_lo common_diff_hi exercise_diff_lo exercise_diff_hi stretch_diff_lo stretch_diff_hi',threshold)
print('Checked baseline means and variances, two conditional linear contrasts and flag bounds.')
