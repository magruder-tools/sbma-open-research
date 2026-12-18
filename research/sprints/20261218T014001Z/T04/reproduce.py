"""Aggregate trial arithmetic. Python 3.10+ and SciPy. No individual data."""
from csv import DictReader, writer
from math import sqrt, floor, ceil
from pathlib import Path
from scipy.stats import t, fisher_exact

BASE=Path(__file__).resolve().parent
def read(name):
    with (BASE/name).open() as f:
        return {(r['study'], r['arm'], int(r['week']), r.get('score','ALSFRS-R')): r
                for r in DictReader(f)}

def write(name,header,rows):
    with (BASE/name).open('w',newline='') as f:
        w=writer(f,lineterminator='\n')
        w.writerow(header.split())
        for row in rows:
            w.writerow([round(float(x),6) if isinstance(x,float) else x for x in row])

def components(r):
    n,m,s=int(r['n']),float(r['mean_delta']),float(r['sd_delta'])
    return n,m,s

def ci(*signed):
    d=sum(sign*m for sign,(_,m,_) in signed)
    var=sum(s*s/n for _,(n,m,s) in signed)
    df=var**2/sum((s*s/n)**2/(n-1) for _,(n,m,s) in signed)
    se=sqrt(var)
    half=t.ppf(.975,df)*se
    return d,d-half,d+half,se,df

def plausible(r):
    # Necessary conditions for rounded summaries of raw integer changes.
    n,m,s=components(r)
    def radius(k):
        return .5*10**(-len(r[k].split('.')[1]))+1e-10
    rm,rs=radius('mean_delta'),radius('sd_delta')
    for S in range(ceil(n*(m-rm)),floor(n*(m+rm))+1):
        for Q in range(ceil((n-1)*(s-rs)**2+S**2/n),floor((n-1)*(s+rs)**2+S**2/n)+1):
            if (Q-S)%2:
                continue
            std=sqrt((Q-S**2/n)/(n-1))
            p=2*t.sf(abs(S/sqrt(n)/std),n-1)
            printed=r['p_within']
            if printed.startswith('<'):
                okay=p<.001
            else:
                # Permit either rounding to nearest or truncation to 3 decimals.
                okay=-.0005<=p-float(printed)<.001
            if okay:
                yield S,Q,S/n,std,p

def wilson(x,n):
    p=x/n
    z=1.959963984540054
    a=(p+z*z/(2*n))/(1+z*z/n)
    b=z/(1+z*z/n)*sqrt(p*(1-p)/n+z*z/(4*n*n))
    return a-b,a+b

def risk(x,n,y,m):
    """Difference in proportions and 95% Newcombe hybrid score interval."""
    p1,p0=x/n,y/m
    l1,h1=wilson(x,n)
    l0,h0=wilson(y,m)
    d=p1-p0
    return d,d-sqrt((p1-l1)**2+(h0-p0)**2),d+sqrt((h1-p1)**2+(p0-l0)**2),float(fisher_exact([[x,n-x],[y,m-y]])[1])

data=read('changes.csv')
response=read('responses.csv')
assert len(data)==24 and len(response)==8
fits=[]
vectors={}
for key,r in data.items():
    choices=list(plausible(r))
    if not choices:
        raise ValueError('Check inputs or integer assumption',key)
    for S,Q,m,s,p in choices:
        fits.append((*key,len(choices),S,Q,m,s,p))
    if len(choices)==1:
        vectors[key]=(int(r['n']),choices[0][2],choices[0][3])
for key,r in response.items():
    assert int(r['deterioration_1_count'])+int(r['maintained'])+int(r['improvement_1_count'])==int(r['n'])==int(data[key]['n'])
    assert -3==int(r['deterioration_2_cut'])<=int(r['deterioration_1_cut'])
write('compatible_moments.csv','study arm week score count_possible sum sum_squares mean sd p_within',fits)

contrasts=[]
standardized={}
for week in (24,48):
    for score in ('ALSFRS-R','QMG','ALSAQ-5'):
        scale=-1 if score=='ALSFRS-R' else 1
        for estimate in ('printed','integer_fit'):
            both=[]
            for arm in ('placebo','active'):
                if estimate=='integer_fit' and any((study,arm,week,score) not in vectors for study in ('11DB','06DB')):
                    continue
                def get(study):
                    key=study,arm,week,score
                    return components(data[key]) if estimate=='printed' else vectors[key]
                newer,older=get('11DB'),get('06DB')
                d,lo,hi,se,df=ci((1,newer),(-1,older))
                pool=sqrt(sum((n-1)*s**2 for n,m,s in (newer,older))/(newer[0]+older[0]-2))
                contrasts.append((estimate,week,score,arm,d,lo,hi,se,df,pool,scale*d/pool))
                if estimate=='printed':
                    standardized[week,score,arm]=scale*d/pool,se/pool
                sign=1 if arm=='active' else -1
                both.extend(((sign,newer),(-sign,older)))
            if len(both)==4:
                contrasts.append((estimate,week,score,'active_minus_placebo',*ci(*both),'',''))
write('comparisons.csv','estimate week score arm later_minus_earlier lo95 hi95 se df pooled_change_sd standardized_worsening',contrasts)

sensitivity=[]
for arm in ('placebo','active'):
    for week in (24,48):
        a,sa=standardized[week,'ALSFRS-R',arm]
        b,sb=standardized[week,'QMG',arm]
        for rho in (-1,-.5,0,.5,1):
            se=sqrt(sa**2+sb**2-2*rho*sa*sb)
            sensitivity.append((arm,week,a,b,a-b,rho,se,a-b-1.96*se,a-b+1.96*se))
write('covariance.csv','arm week alsfrs_r qmg difference assumed_correlation se lo95_normal_fixed_sd hi95_normal_fixed_sd',sensitivity)

res=[]
for arm in ('placebo','active'):
    for week in (24,48):
        for name,column in [('local','deterioration_1'),('matched','deterioration_2')]:
            s=[]
            for study in ('11DB','06DB'):
                row=response[study,arm,week,'ALSFRS-R']
                s.append(tuple(int(row[k]) for k in [column+'_cut',column+'_count','n']))
            (a,x,n),(b,y,m)=s
            res.append((arm,week,name,b,y,m,y/m,a,x,n,x/n,*risk(x,n,y,m)))
write('deterioration.csv','arm week rule early_cut early_events early_total early_fraction later_cut later_events later_total later_fraction later_minus_earlier lo95 hi95 fisher_two_sided',res)

# Rounded means alone, all 48-week placebo changes. Sensitivity to one overlap
# and assigned worst possible missing ALSFRS-R changes under 0..48 scale.
early,late=[components(data[study,'placebo',48,'ALSFRS-R']) for study in ('06DB','11DB')]
assert early[0]==98 and late[0]==42
bounds=[]
for label,total0,total1,drop in [('rounding',98,42,0),('drop_one_early',98,42,1),('all_dosed',99,42,0),('all_randomized',102,44,0)]:
    possibilities=[]
    for diff in [-7,6] if drop else [0]:
        for orientation in [-1,1]:
            mu0=(98*(early[1]-.05*orientation)-diff-(total0-98)*48*orientation)/(total0-drop)
            mu1=(42*(late[1]+.005*orientation)+(total1-42)*48*orientation)/total1
            possibilities.append(mu1-mu0)
    bounds.append((label,min(possibilities),max(possibilities)))
write('bounds.csv','scenario minimum_difference maximum_difference',bounds)
print(len(data),'change rows and',len(response),'categorical rows checked.')
