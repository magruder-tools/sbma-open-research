"""G14. Aggregate-only demographic sensitivity checks. No individual data or genotype prediction."""
import csv
from io import StringIO
from math import fsum, inf
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
P = 37/117734
C = 1/30303
M = 30820/117734
S = 82/95
N = 27827831
G = C/P
FREQUENCIES = [('pooled', P), ('lower', 1/4386), ('upper', 1/2309),
               ('men',10/30820), ('women_X',27/86914)]


def read(name):
    with (ROOT/name).open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def emit(name, header, rows):
    out = StringIO()
    writer = csv.writer(out, delimiter='\t', lineterminator='\n')
    writer.writerow(header.split())
    for row in rows:
        writer.writerow([format(x, '.10g') if isinstance(x,float) else x for x in row])
    path = ROOT/name
    if '--write' in sys.argv:
        path.write_text(out.getvalue())
    else:
        assert out.getvalue() == path.read_text(), f'Result differs in {name}'
    print(name, len(rows), 'rows')


def dot(x,y):
    return fsum(a*b for a,b in zip(x,y,strict=True))


def kernel(w, r=1., delay=0, horizon=1000):
    """Conservative contribution, conditional on latent onset in age year k.
    For an attained-age bin a count only unambiguous post-lag ages. With
    mortality, use the largest possible elapsed duration and omit open 90+.
    """
    assert 0 < r <= 1 and delay >= 0
    end = 91 if r==1. and horizon>=1000 else 90
    return [fsum(w[a]*r**((a+1-k)/10)
                 for a in range(k+delay+1, min(k+horizon,end))) for k in range(91)]


def lower(x, y, goal):
    """Minimize E[y] with E[x] <= goal over finite support. Check dual and primal."""
    best = min((v,i,i,1.,v,0.) for i,(u,v) in enumerate(zip(x,y)) if u<=goal)
    for i,(a,b) in enumerate(zip(x,y)):
        if a>goal:
            continue
        for j,(c,d) in enumerate(zip(x,y)):
            if c<=goal or d>=b:
                continue
            t = (c-goal)/(c-a)
            slope = (d-b)/(c-a)
            best = min(best,(t*b+(1-t)*d,i,j,t,b-slope*a,slope))
    value,i,j,t,intercept,slope = best
    assert 0<=t<=1 and t*x[i]+(1-t)*x[j]<=goal+1e-12
    assert slope<=0 and min(v-intercept-slope*u for u,v in zip(x,y))>=-1e-9
    assert abs(intercept+slope*goal-value)<1e-9
    return value,i,j,t,intercept,slope


SCENARIOS = [('none',1.,0,1000), ('lag5',1.,5,1000),
             ('ratio_floor',S,0,1000), ('ratio_floor_lag5',S,5,1000),
             ('ratio_floor_lag10',S,10,1000), ('stress70',.7,0,1000),
             ('first10_only',S,0,10)]


def witness(age_w):
    rows = []
    years = list(range(91))
    for case,r,d,horizon in SCENARIOS:
        u = kernel(age_w,r,d,horizon)
        for source,p,start in [(name,rate,0) for name,rate in FREQUENCIES]+[('adult20',P,20)]:
            a = list(lower(u[start:], years[start:], C/p))
            b = list(lower(years[start:], u[start:], 58.6))
            for result in (a,b):
                result[1] += start
                result[2] += start
            rows.append([case,source,p,C/p,*a,1e5*p*b[0],*b[1:]])
    assert abs(rows[0][4]-70.526149212564)<1e-8
    emit('witness.tsv','scenario source p target_H mean_min k1 k2 weight_k1 intercept slope '
         'floor_per100k_mean58_6 j1 j2 weight_j1 floor_intercept floor_slope',rows)


def band_weights(w,start,end):
    v = [a if start<=age<end else 0. for age,a in zip(range(0,95,5),w)]
    return [a/fsum(v) for a in v]


def trend(w,f,b,g,p):
    """Least admissible max/min across ages, or infinity for impossible interpolation."""
    c = [x*z-g*y for x,z,y in zip(w,f,b)]
    pos,neg = fsum(max(0,a) for a in c), fsum(max(0,-a) for a in c)
    floor = min(a*z/y for a,z,y in zip(w,f,b) if y>0)
    if pos<=neg:
        return 1.,floor
    if neg==0:
        return inf,floor
    ratio = pos/neg
    profile = [ratio if a<0 else 1. for a in c]
    scale = p/dot(b,profile)
    assert scale*ratio<=1. and abs(dot(profile,c))<1e-10
    return ratio,floor


def transport(w,F,mixes):
    rows = []
    for d in range(0,40,5):
        for shift in (0.,-.015,.015):
            f = ([0.]*(d//5)+[min(1.,max(0.,x+shift)) for x in F])[:19]
            m = dot(w,f)
            for source,p in FREQUENCIES[:2]:
                for label,b in mixes:
                    ratio,floor = trend(w,f,b,C/p,p)
                    rows.append([d,shift,source,label,m,p*m*1e5,m*p/C,
                                 max(1.,m*p/C), ratio,p*floor*1e5])
    emit('transport.tsv','delay_yr cdf_delta p_source sample_age_weights activated_fraction '
         'per100k_constant_p vs_comparator R_any_lower R_for_sample min_per100k_any_profile_bound',
         rows)


def solve(fn,lo,hi):
    assert fn(lo)<=0 and fn(hi)>=0
    for _ in range(65):
        mid=(lo+hi)/2
        if fn(mid)>0:
            hi=mid
        else:
            lo=mid
    return (lo+hi)/2


def living(w,b,f,h,q=1.):
    """Observed weights w and b are age fractions of the living target and male sample.
    f denotes cumulative latent onset, h the remaining symptomatic mass relative
    to background survival. No pre-onset differential loss. Women unaffected.
    """
    rel_alive=[1-z+a for z,a in zip(f,h)]
    rel_enrol=[1-z+q*a for z,a in zip(f,h)]

    def observed(p):
        sampled=dot(b,[p*x/(1-p+p*x) for x in rel_enrol])
        return (1-M)*p+M*sampled
    p=solve(lambda u:observed(u)-P,0.,.1)
    assert abs(observed(p)-P)<1e-12
    if q<=1:
        assert P-1e-12<=p<=P/(1-M)+1e-12
    active=dot(w,[p*a/(1-p+p*x) for a,x in zip(h,rel_alive)])
    return p,active


def sampling(w,F,mixes):
    rows = []
    for d in (0,5,15):
        f=([0.]*(d//5)+F)[:19]
        mass=[v-u for u,v in zip([0.]+f,f)]
        for r in (1.,S):
            h=[fsum(mass[j]*r**((i-j)/2) for j in range(i+1)) for i in range(19)]
            for name,b in mixes:
                for q in (0.,.5,1.,2.):
                    p,v=living(w,b,f,h,q)
                    if r==1 and q==1:
                        assert abs(v-P*dot(w,f))<1e-12
                    rows.append([d,r,name,q,p*1e5,v*1e5])
    emit('sampling.tsv','delay_yr relative_survival_10y sample_age_weights '
         'male_relative_enrolment baseline_per100k active_per100k',rows)


def falsification(age_w):
    ages=[a+.5 for a in range(90)]+[92.5]
    f=[float(a>=58.6) for a in ages]

    def compare(z):
        h=[0. if a<58.6 else S**((a-58.6)/10)*(1. if a<=68.6 else z) for a in ages]
        return living(age_w,age_w,f,h)
    z=solve(lambda v:compare(v)[1]-C,0.,1.)
    assert abs(compare(z)[1]-C)<1e-12
    print('Counterexample. Same ten-year ratio. Beyond year ten multiply by',f'{z:.9f}')
    for multiplier in (0.,z,1.):
        p,a=compare(multiplier)
        print('tail multiplier, baseline and active per 100,000',
              *(format(t,'.9g') for t in (multiplier,1e5*p,1e5*a)))


def main():
    counts=[int(row['men']) for row in read('england.tsv')]
    assert sum(counts)==N and len(counts)==91
    age_w=[n/N for n in counts]
    witness(age_w)
    falsification(age_w)
    w=[sum(counts[i:i+5])/N for i in range(0,91,5)]
    F=[float(row['cdf_approx']) for row in read('onset.tsv')]
    assert len(F)==19 and F==sorted(F) and F[0]==0 and F[-1]==1
    mixes=[('England',w),('age40_69',band_weights(w,40,70)),('age65plus',band_weights(w,65,95))]
    transport(w,F,mixes)
    sampling(w,F,mixes)
    print('Published and reconstructed age factors',1/6887/P,dot(w,F))
    print('Fixed-denominator exclusion threshold',37*(1-6887*C))
    print('Active windows, years and models per 100,000')
    for length in (5,10,15,20):
        shift=([0.]*(length//5)+F)[:19]
        print(length,format(P*1e5*(dot(w,F)-dot(w,shift)),'.6f'))
    print('Male selection alone, maximum inflation',1/(1-M))


if __name__=='__main__':
    main()
