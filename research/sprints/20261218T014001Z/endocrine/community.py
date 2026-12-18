"""H01-H03. Community calibration from released CDC aggregates and public-use files.
All outputs are aggregate statistics. No individual records are saved.
"""
import sys,io,csv,hashlib,urllib.request
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t
from scipy.special import expit,logit
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'T19'))
from sources import cycle,read_part,source
from design import cluster_design,estimate,se,calibrate,moment,influence
def dataset(path=None):
    d=cycle('L',path,keep_index=True)
    # Use only the named public lab variables here.
    L=read_part('L','TST',path)
    R='RXQ_RX_L.xpt'
    if path:b=(Path(path)/R).read_bytes()
    else:
        with urllib.request.urlopen('https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/'+R,timeout=60) as f:b=f.read()
    assert hashlib.sha256(b).hexdigest()=='b801ca006aa8b505f597c4b28221e6f8c8b033781f214c16d45a114c5b564211'
    rx=pd.read_sas(io.BytesIO(b),format='xport').set_index('SEQN',verify_integrity=True)['RXQ033']
    vars=['LBDTSTSI','LBXLUH','LBXSHBG','LBXFSH','LBDLUHLC','LBDTSTLC']
    assert L.LBXLUH.count()==7014 and L.LBDTSTSI.count()==7160 and L.LBXSHBG.count()==7191
    d=d.join(L[vars],validate='1:1').join(rx,validate='1:1').reset_index(drop=True)
    # Official LBDTSTSI is rounded. Main product uses its supplied SI values.
    d['Tnm']=d.LBDTSTSI
    d['LH']=d.LBXLUH
    d['ASI']=d.Tnm*d.LH
    d['adult']=d.RIAGENDR.eq(1)&d.age.between(27,78)
    d['paired']=d.ASI.notna()&d.w.gt(0)
    d['M']=d.adult&d.paired
    assert d.loc[d.M,'ASI'].min()>0
    return d
def out(name,rows):
    data=pd.DataFrame(list(rows))
    assert not set(data.columns).intersection({'SEQN','RIDAGEYR','SDMVPSU','SDMVSTRA','RIAGENDR'})
    (root/'results').mkdir(exist_ok=True)
    data.to_csv(root/'results'/(name+'.csv'),index=False,float_format='%.8g')
def windows(d):
    q=d.M;am=d.PHDSESN.eq(0)&(d.fast>=8)
    normal=d.LH.between(1,8)&d.Tnm.between(10,29)
    # The Italian paper specifies 27-78. Ages 80 and over are top-coded by NHANES.
    return [('Italy_age',q,(57.3,10.2)),('unadjusted',q,None),
            ('no_diabetes_cancer',q&d.DIQ010.eq(2)&d.MCQ220.eq(2),(57.3,10.2)),
            ('no_recent_prescriptions',q&d.RXQ033.eq(2),(57.3,10.2)),
            ('morning_fast8',q&am,(57.3,10.2)),('later',q&d.PHDSESN.gt(0),(57.3,10.2)),
            ('above_limits_of_detection',q&d.LBDTSTLC.eq(0)&d.LBDLUHLC.eq(0),(57.3,10.2)),
            ('exclude_LH_below_1',q&(d.LH>=1),(57.3,10.2)),
            ('both_in_reference',q&normal,(57.3,10.2)),
            ('Ulm_age_only',q,(55.7,11.9))]+[
          (str(y)+'s',d.paired&d.RIAGENDR.eq(1)&d.age.between(y,y+9),None)for y in range(30,80,10)]
def values(d):
    a=d.ASI;h=d.LH;x=d.Tnm;sig=d.LBXSHBG
    return {'mean_product':a,'above_138':a>138,'at_least_138':a>=138,'above_120':a>120,
       'both_normal_and_over_138':h.between(1,8)&x.between(10,29)&(a>138),
       'both_high':(x>29)&(h>8),'T_over29':x>29,'LH_over8':h>8,'T_below10':x<10,
       'opposite_high_T_low_LH':(x>29)&(h<1),'LH_below1':h<1,
       'mean_T':x,'mean_LH':h,'mean_SHBG':sig,'mean_FSH':d.LBXFSH,
       'SHBG_over76_7':(sig>76.7).astype(float).where(sig.notna()),
       'over_138_convert_direct':(d.LBXTST*.0347*h>138),
       'over_138_mass_288':(d.LBXTST*(10/288.4244)*h>138),
       'LH_below_detection':d.LBDLUHLC,'T_below_detection':d.LBDTSTLC}
def logistic(r):
    m=r['mean'];s=r['se']
    if not s>0 or not 0<m<1:return (None,None)
    z=t.ppf(.975,r['df'])*s/(m*(1-m))
    return expit([logit(m)-z,logit(m)+z])
def balance(d,target):
    if not target:return 'none',(57.3,10.2,28,5)
    return 'age',(*target,28,5)
def primary(d):
    des=cluster_design(d);a={}
    for group,mask,target in windows(d):
        for k,val in values(d).items():
            kind,targets=balance(d,target)
            r,u=estimate(d,des,d.w,val.astype(float),mask,kind,targets,
                     jk=group in ('Italy_age','Ulm_age_only','no_recent_prescriptions','morning_fast8') and k in ('mean_product','above_138','above_120'))
            if k=='above_138':a[group]=(r,u)
            binary=not k.startswith('mean')
            low,high=logistic(r) if binary else (r['lo'],r['hi'])
            yield dict(group=group,stat=k,n=r['n'],n_eff=r['n_eff'],max_weight=r['max_weight'],df=r['df'],
                       mean=r['mean'],se=r['se'],lo=low,hi=high,se_jk=r.get('se_jk'),max_leave_psu_shift=r.get('max_leave_psu_shift'),
                       age=r['age'],age_sd=r['age_sd'])
    tests=[]
    for x,y in [('70s','30s'),('morning_fast8','later'),('Italy_age','no_recent_prescriptions')]:
        v,w=a[x];p,r=a[y]
        delta=v['mean']-p['mean'];sd=se(w-r,des[1]);df=min(v['df'],p['df']);j=sd*t.ppf(.975,df)
        tests.append(dict(test='above_138',first=x,second=y,difference=delta,se=sd,df=df,low=delta-j,high=delta+j))
    out('deltas',tests)
def audit(d):
    c=d.loc[d.adult]
    yield dict(age_eligible_examined=len(c),has_weight=(c.w>0).sum(),testosterone=c.Tnm.count(),
               LH=c.LH.count(),paired_with_weight=c.M.sum(),paired_with_SHBG=(c.M&c.LBXSHBG.notna()).sum(),
               paired_with_RX_response=(c.M&c.RXQ033.isin([1,2])).sum(),paired_with_fasting=(c.M&c.fast.notna()).sum(),
               si_difference_over_001=((c.Tnm-c.LBXTST*.0347).abs()>.001).sum())
if __name__=='__main__':
    frame=dataset(sys.argv[1] if len(sys.argv)>1 else None)
    out('availability',audit(frame))
    out('primary',primary(frame))
