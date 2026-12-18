"""B08b aggregate contrasts, Querin Table 3 and Kawase Tables 1,4. Python 3.9+ with scipy."""
from pathlib import Path
import math,csv
from scipy.stats import fisher_exact,binomtest,chi2_contingency,t
from scipy.stats.contingency import odds_ratio
from scipy.optimize import brentq
OUT=Path(__file__).resolve().parents[1]/'results'
OUT.mkdir(exist_ok=True)
def save(name,rows):
    with (OUT/(name+'.csv')).open('w',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        wr.writeheader()
        for r in rows:
            wr.writerow({k:format(v,'.10g') if isinstance(v,float) else v for k,v in r.items()})

# Tuple is (SBMA mean, SBMA SD, comparison mean, comparison SD), g/cm^2.
regions={
 'Japan':(109,21, (.91,.12,.89,.09), [
   ('arm',(.70,.07,.79,.05)),('leg',(1.10,.12,1.19,.10)),('pelvis',(1.07,.14,1.17,.09))]),
 'Italy':(61,60,(1.19,.19,1.08,.21),[('femur',(.97,.22,1.02,.19))])}

def varcap(a,b,rho,h):
    # Max over SD rounding boxes given observed sample correlation >= rho.
    return max(x*x+y*y-2*rho*x*y for x in (a-h,a+h) for y in (b-h,b+h))
def holm(rows,key):
    order=sorted(range(len(rows)),key=lambda k: rows[k][key])
    prev=0
    for i,k in enumerate(order):
        prev=min(1,max(prev,(len(rows)-i)*rows[k][key]))
        rows[k]['holm_p_bound']=prev
        rows[k]['bonferroni_p_bound']=min(1,len(rows)*rows[k][key])
def contrast(n,m,y,x,rho,h):
    a,sa,b,sb=x
    c,sc,d,sd=y
    diff=(a-c)-(b-d)
    se=math.sqrt(varcap(sa,sc,rho,h)/n+varcap(sb,sd,rho,h)/m)
    nu=min(n,m)-1
    half=4*h+t.ppf(.975,nu)*se
    p=2*t.sf(max(0,abs(diff)-4*h)/se,nu)
    return dict(sbma_site_minus_spine=a-c,control_site_minus_spine=b-d,
        contrast=diff,se_bound=se,df_floor=nu,lo95=diff-half,hi95=diff+half,p_bound=p)
rows=[]
for rho in (-1,0,.25,.5):
    for h in (.005,0):
        fam=[]
        for location,(n,m,y,sites) in regions.items():
            for site,x in sites:
                fam.append(dict(country=location,site=site,correlation_floor=rho,
                    rounding_radius=h,**contrast(n,m,y,x,rho,h)))
        holm(fam,'p_bound')
        rows.extend(fam)
save('regional_interactions',rows)
assert sum(r['p_bound']<.05 for r in rows[:4])==1
assert all(r['holm_p_bound']<.05 for r in rows[8:12])

# For the true ratio R>0, X-RY has population mean zero. Test this
# within each group at .025. Bonferroni controls joint coverage for
# the two ratios for a single pair of regions. Widen for rounding.
def ratio_ci(n,x,sx,y,sy,rho,h=.005):
    critical=t.ppf(1-.05/4,n-1)
    def uncertainty(r):
        return h*(1+r)+critical*math.sqrt((sx+h)**2+(r*(sy+h))**2-2*rho*r*(sx+h)*(sy+h))/math.sqrt(n)
    lo=brentq(lambda r:x-r*y-uncertainty(r),0,x/y)
    hi=brentq(lambda r:x-r*y+uncertainty(r),x/y,10)
    return lo,hi
rat=[]
for rho in (-1,0):
    for loc,(n,m,y,sites) in regions.items():
        for site,x in sites:
            a,b=ratio_ci(n,x[0],x[1],y[0],y[1],rho)
            c,d=ratio_ci(m,x[2],x[3],y[2],y[3],rho)
            rat.append(dict(country=loc,site=site,correlation_floor=rho,sbma_site_over_spine=x[0]/y[0],
                control_site_over_spine=x[2]/y[2],ratio_of_ratios=x[0]*y[2]/(x[2]*y[0]),
                sbma_lo=a,sbma_hi=b,control_lo=c,control_hi=d,
                disjoint_under_simultaneous_95pct=(b<c or d<a)))
save('regional_ratios',rat)

# If identical anatomical variable and common calibration, T=(B-A)/S.
# S must equal both SD(B)/SD(T) and range(B)/range(T).
cal=[]
for site,b,t0,cb,ct,rb,hb,rt,ht in [
 ('lumbar',.19,1.38,.21,.95,1.42-.79,.01,5.2-(-1.5),.10),
 ('femur',.22,1.16,.19,.72,1.9-.26,.055,1.9-(-4.31),.055)]:
    def interval(x,dx,y,dy):return ((x-dx)/(y+dy),(x+dx)/(y-dy))
    s=interval(b,.005,t0,.005)
    c=interval(cb,.005,ct,.005)
    r=interval(rb,hb,rt,ht)
    def overlaps(u,v):return max(u[0],v[0])<=min(u[1],v[1])
    assert not overlaps(s,r) and not overlaps(s,c)
    cal.append(dict(site=site,SBMA_sd_ratio_lo=s[0],SBMA_sd_ratio_hi=s[1],
        control_sd_ratio_lo=c[0],control_sd_ratio_hi=c[1],
        SBMA_range_ratio_lo=r[0],SBMA_range_ratio_hi=r[1]))
save('italian_scale_check',cal)

# Exclusive site categories fit the Italian case totals. Sensitivity
# includes an alternative reading of controls and a single reassignment.
cats=[]
for name,a,b,c,d in [
 ('discordant only, exclusive categories',20,1,9,6),
 ('one control reassignment',20,1,10,5),
 ('one SBMA reassignment',19,2,9,6),
 ('inclusive control rows instead',20,1,6,3),
 ('either site low vs neither',25,36,18,42),
 ('any femoral low vs normal femur',24,37,12,48),
 ('any lumbar low vs normal lumbar',5,56,9,51),
 ('printed femoral row vs remainder',20,41,9,51),
 ('printed lumbar row vs remainder',1,60,6,54)]:
    tab=[[a,b],[c,d]]
    raw,p=fisher_exact(tab)
    conditional=odds_ratio(tab)
    lim=conditional.confidence_interval()
    pearson=chi2_contingency(tab,correction=False).pvalue
    cats.append(dict(scenario=name,sbma_first=a,sbma_other=b,control_first=c,control_other=d,
        sample_OR=raw,conditional_OR=conditional.statistic,central_exact_lo=lim.low,
        central_exact_hi=lim.high,two_sided_Fisher=p,uncorrected_Pearson=pearson))
save('italian_site_counts',cats)
def tip(name,value):return dict(item=name,value=value)
save('secondary',[
    tip('Italian SBMA McNemar exact p among 21 discordant',binomtest(20,21).pvalue),
    tip('Italian controls McNemar exact p among 15 discordant',binomtest(9,15).pvalue),
    tip('Italian fraction of reported low classifications outside lumbar-only use',20/25),
    tip('Japanese ratio of mean heights',169.4/172.6),
    tip('Japanese cutoff Fisher p',fisher_exact([[18,91],[0,21]]).pvalue),
    tip('Minimum interval fracture reporters outside baseline cutoff, conditional',27-18),
    tip('Maximum fraction of interval fracture reporters inside cutoff, conditional',18/27)])
print('Wrote five aggregate site and classification tables.')
