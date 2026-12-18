"""B08b. Descriptive analysis of public-use CDC NHANES DXA measurements.
Read https://www.cdc.gov/nchs/policy/data-user-agreement.html before use.
Statistical reporting and analysis only. No individual outputs. Only joins
within public modules of the same NHANES cycle by their official survey key.
Pass a directory containing released XPT files as argument 1 for offline use.
Otherwise the public files (about 40 MB combined) are read directly in memory.
"""
import csv,sys,hashlib,io,urllib.request
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import ConvexHull
from scipy.stats import spearmanr, t as tdist

BASE=Path(__file__).resolve().parents[1]
OUT=BASE/'results'
OUT.mkdir(exist_ok=True)
with open(BASE/'source_hashes.tsv') as f:
    sources={r['source']:r for r in csv.DictReader(f,delimiter='\t')}
def read(name,c):
    file=f'{name}_{c}.xpt'
    source=sources[file]
    year=2011+2*('GHIJ'.index(c))
    url=f'https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/{year}/DataFiles/{file}'
    assert url==source['url']
    if len(sys.argv)>1:
        raw=(Path(sys.argv[1])/file).read_bytes()
    else:
        with urllib.request.urlopen(url,timeout=120) as f:
            raw=f.read()
    if hashlib.sha256(raw).hexdigest()!=source['sha256']:
        raise RuntimeError('Inspect changed public file before rerunning: '+file)
    df=pd.read_sas(io.BytesIO(raw),format='xport').set_index('SEQN',verify_integrity=True)
    return df

def save(name,rows):
    d=pd.DataFrame(rows)
    d.to_csv(OUT/(name+'.csv'),index=False,float_format='%.8g',lineterminator='\n')

# pandas may read a SAS XPORT zero as 5.3976e-79. Treat near-zero flags as zero.
# QC rules in CDC DXX, DXXFEM, DXXSPN documentation.
def process(c):
    demo=read('DEMO',c)[['RIAGENDR','RIDAGEYR','RIDRETH3','WTMEC2YR','SDMVSTRA','SDMVPSU']].rename(
        columns={'RIDAGEYR':'age','RIDRETH3':'category','WTMEC2YR':'weight'})
    all_mec=demo[demo.weight>1e-10]
    design=all_mec[['SDMVSTRA','SDMVPSU']].drop_duplicates()
    men=all_mec[all_mec.RIAGENDR==1].copy()
    size=read('BMX',c)[['BMXHT','BMXWT']].rename(columns={'BMXHT':'height','BMXWT':'mass'})
    wb=read('DXX',c)
    a=men[men.age.between(40,59)].join(size,validate='one_to_one').join(wb,validate='one_to_one')
    flow=dict(cycle=c,examined_men_40_59=len(a))
    limbs=['LA','RA','LL','RL']
    flags=['DXA'+z+k for z in limbs+['TR','HE'] for k in ('BV','TV')]
    ok=(a.DXAEXSTS==1) & (a[flags].abs().lt(1e-10).all(axis=1))
    w=a[ok].copy()
    flow['all_regions_valid']=len(w)
    w['arm']=(w.DXXLABMD+w.DXXRABMD)/2
    w['leg']=(w.DXXLLBMD+w.DXXRLBMD)/2
    w['spine']=(w.DXXTSBMD+w.DXXLSBMD)/2
    w['spine_area']=(w.DXXTSBMC+w.DXXLSBMC)/(w.DXXTSA+w.DXXLSA)
    w['pelvis']=w.DXXPEBMD
    w['lumbar_segment']=w.DXXLSBMD
    w['alst']=w[['DXD'+z+'LE' for z in limbs]].sum(axis=1,min_count=4)/1000
    w['fat']=w.DXDTOFAT/1000
    w['lean']=w.DXDTOLE/1000
    w['smi']=w.alst/(w.height/100)**2
    cov=['age','height','mass','category','weight','SDMVSTRA','SDMVPSU']
    w=w[cov+['arm','leg','pelvis','spine','spine_area','lumbar_segment','alst','fat','lean','smi']].dropna()
    flow['whole_body_analyzed']=len(w)
    w['cycle']=c
    if c not in 'HJ':
        return flow,w,None,None,design
    central=read('DXXSPN',c).join(read('DXXFEM',c),validate='one_to_one',how='inner')
    d=men[men.age.between(50,69)].join(central,validate='one_to_one')
    flow['examined_men_50_69']=len(d)
    cflags=['DXXOSBCC','DXXFMBCC']+[f'DXXL{i}BCC' for i in range(1,5)]
    d=d[(d.DXASPNST==1)&(d.DXAFMRST==1)&(d[cflags].abs().lt(1e-10).all(axis=1))].copy()
    d=d[['age','category','weight','DXXNKBMD','DXXOFBMD','DXXOSBMD']].dropna().rename(
        columns={'DXXNKBMD':'neck','DXXOFBMD':'hip','DXXOSBMD':'central_spine'})
    flow['central_analyzed']=len(d)
    d['cycle']=c
    pair=w.join(d[['neck','hip','central_spine']],how='inner',validate='one_to_one')
    assert pair.age.between(50,59).all()
    flow['same_person_pairs_50_59']=len(pair)
    return flow,w,d,pair,design

records=[process(c) for c in 'GHIJ']
save('nhanes_flow',[r[0] for r in records])
def pooled(i):
    return pd.concat([r[i] for r in records if r[i] is not None],ignore_index=True)
whole,central,overlap=(pooled(i) for i in (1,2,3))
assert whole.shape[0]>500 and central.shape[0]>500 and overlap.shape[0]>100

def groups(d,allcycles):
    yield 'pooled',d
    yield 'earlier',d[d.cycle.isin(list('GH'))]
    yield 'later',d[d.cycle.isin(list('IJ'))]
    if allcycles:
        yield 'non_Hispanic_Asian',d[d.category==6]
        yield 'age_50_59',d[d.age.between(50,59)]
def corr(a,b,w=None):
    cov=np.cov(a,b,aweights=w)
    return cov[0,1]/np.sqrt(cov[0,0]*cov[1,1])
rows=[]
for d,kind,sites,axial in [(whole,'whole_body',['arm','leg','pelvis'],'spine'),
                            (central,'central',['neck','hip'],'central_spine')]:
    for group,x in groups(d,True):
        assert len(x)>=30
        for site in sites:
            rows.append(dict(scan=kind,group=group,n=len(x),site=site,axial=axial,
                mean_site=x[site].mean(),mean_axial=x[axial].mean(),mean_difference=(x[site]-x[axial]).mean(),
                correlation=corr(x[site],x[axial]),MEC_weighted_correlation=corr(x[site],x[axial],x.weight),
                correlation_area_spine=(corr(x[site],x.spine_area) if kind=='whole_body' else np.nan)))
save('nhanes_correlations',rows)

# Central and whole-body comparison within people. The sample fifths are
# descriptive and use the within-comparison 20th percentile, keeping ties.
def compare(x,group,n1,n2,a,b):
    r=dict(group=group,n=len(x),regional=n1,central=n2,pearson=corr(a,b),
        MEC_weighted_pearson=corr(a,b,x.weight),spearman=spearmanr(a,b).statistic)
    a_lo=a<=np.quantile(a,.2)
    b_lo=b<=np.quantile(b,.2)
    both=(a_lo & b_lo).sum()
    r.update(n_low_regional=int(a_lo.sum()),n_low_central=int(b_lo.sum()),
        pct_low_central_also_low_regional=(100*both/b_lo.sum() if both>=10 and b_lo.sum()-both>=10 else np.nan))
    return r
pairs=[]
for g,x in groups(overlap,False):
    for site in ['arm','leg','pelvis']:
        for target in ['neck','hip']:
            pairs.append(compare(x,g,site,target,x[site],x[target]))
            for axial in ['spine','spine_area']:
                pairs.append(compare(x,g,f'{site}_minus_{axial}',f'{target}_minus_central_spine',x[site]-x[axial],x[target]-x.central_spine))
    for s in ['spine','spine_area','lumbar_segment']:
        pairs.append(compare(x,g,s,'central_spine',x[s],x.central_spine))
save('nhanes_site_comparison',pairs)

# Kawase Tables 1 and 4. Japanese SBMA and control group summaries.
K=np.array([53.8,169.4,16.43,18.75])
C=np.array([54.5,172.6,23.48,15.47])
exps=['age','height','alst','fat']
def support(x,g):
    data=x[exps].to_numpy()
    hull=ConvexHull(data)
    def contains(pt):
        return bool((hull.equations[:,:4] @ pt+hull.equations[:,4]<=1e-9).all())
    def pct(mask):
        return (100*mask.mean()) if min(mask.sum(),len(mask)-mask.sum())>=10 else np.nan
    def window(pt):
        num=int((np.abs(data-pt)<=np.array([5,5,2,5])).all(axis=1).sum())
        return num if num>=10 else '<10'
    return dict(group=g,n=len(x),alst_5pct=x.alst.quantile(.05),alst_median=x.alst.median(),
        smi_5pct=x.smi.quantile(.05),smi_median=x.smi.median(),pct_smi_le_5_71=pct(x.smi<=5.71),
        pct_smi_le_7_88=pct(x.smi<=7.88),sbma_profile_in_hull=contains(K),control_profile_in_hull=contains(C),
        near_sbma_profile=window(K),near_control_profile=window(C))
supports=[]
slopes=[]
for group,x in groups(whole,True):
    supports.append(support(x,group))
    for kind in ['size','composition','composition_BCA_reverse_scenario']:
        design=x[exps].copy()
        if kind=='size':
            design=design[['age','height']]
        elif kind=='composition_BCA_reverse_scenario':
            design['alst']=x.alst/.95
            design['fat']=x.fat-.05*x.lean/.95
        cov=design.columns.to_list()
        # Compare profiles at the same survey cycle and demographic category.
        nuisance=pd.get_dummies(x[['cycle','category']].astype(str),drop_first=True,dtype=float)
        X=np.column_stack([np.ones(len(x)),design,nuisance])
        assert np.linalg.matrix_rank(X)==X.shape[1]
        delta=(K-C)[:len(cov)]
        for weighted in (False,True):
            wt=np.sqrt(x.weight.to_numpy()) if weighted else np.ones(len(x))
            for axial in ['spine','spine_area']:
                Y=x[['arm','leg','pelvis']].to_numpy()-x[axial].to_numpy()[:,None]
                B=np.linalg.lstsq(X*wt[:,None],Y*wt[:,None],rcond=None)[0]
                for j,s in enumerate(['arm','leg','pelvis']):
                    vals=B[1:1+len(cov),j]
                    pred=delta @ vals
                    row=dict(group=group,n=len(x),model=kind,weight='MEC' if weighted else 'unit',
                        outcome=s+'_minus_'+axial,scenario_shift=pred,
                        observed_SBMA_minus_HC=(-.12 if s=='pelvis' else -.11))
                    row.update({'slope_'+q:v for q,v in zip(cov,vals)})
                    slopes.append(row)
save('nhanes_support',supports)
save('nhanes_projections',slopes)

# Design-based sensitivity for the paired sample only. All masked MEC PSUs
# enter the variance calculation, with zero influence outside the domain.
# The two cycles make weights WTMEC2YR/2; the common factor cancels.
# Taylor linearization is approximate. Nonresponse and selection of valid
# scans are not repaired by this variance estimator.
def influence(a,b,wt):
    p=wt/wt.sum()
    def unit(z):
        delta=z-p @ z
        return delta/np.sqrt(p @ (delta**2))
    u,v=unit(a),unit(b)
    r=p @ (u*v)
    score=p*(u*v-.5*r*(u**2+v**2))
    assert abs(score.sum())<1e-10 and abs(corr(a,b,wt)-r)<1e-10
    return r,score

def design_variance(x,score):
    hkeys=['SDMVSTRA','SDMVPSU']
    target=x[hkeys].copy()
    target['score']=score
    design=pd.concat([records[1][4],records[3][4]],ignore_index=True)
    assert not design.duplicated().any()
    psu=design.merge(target.groupby(hkeys,as_index=False).score.sum(),on=hkeys,how='left',validate='one_to_one').fillna({'score':0.})
    v=0.
    df=0
    for h,z in psu.groupby('SDMVSTRA'):
        size=len(z)
        assert size>1
        v+=size*z.score.var(ddof=1)
        df+=size-1
    return np.sqrt(v),df
def add_interval(rows,which,name,r,score,transform):
    se,df=design_variance(overlap,score)
    crit=tdist.ppf(.975,df)
    if transform:
        lo,hi=np.tanh(np.arctanh(r)+np.array([-1,1])*crit*se/(1-r*r))
    else:
        lo,hi=r-crit*se,r+crit*se
    rows.append(dict(regional_axis=which,parameter=name,weighted_value=r,
        linearized_SE=se,design_df=df,lo95=lo,hi95=hi))
design_results=[]
for axis in ['spine','spine_area']:
    x=overlap
    r,s=influence(x.leg,x.neck,x.weight/2)
    v,z=influence(x.leg-x[axis],x.neck-x.central_spine,x.weight/2)
    add_interval(design_results,axis,'raw_leg_vs_neck',r,s,True)
    add_interval(design_results,axis,'leg_difference_vs_neck_difference',v,z,True)
    add_interval(design_results,axis,'raw_correlation_minus_difference_correlation',r-v,s-z,False)
save('nhanes_design_sensitivity',design_results)
print('Verified hashes and wrote six aggregate tables. No participant records exported.')
