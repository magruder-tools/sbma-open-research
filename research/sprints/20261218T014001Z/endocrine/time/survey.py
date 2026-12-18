"""H04. Survey contrasts in men across examination sessions. Aggregates only."""
from pathlib import Path
import sys
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parents[1]/'T19'))
from sources import cycle,read_part
from design import cluster_design,estimate,se
import numpy as np
import pandas as pd
from scipy.stats import t
targets=(57.3,10.2,28.,5.)
def load(code,folder=None):
    d=cycle(code,folder,keep_index=True)
    labs=read_part(code,'TST',folder)
    check={'L':[7014,7014,7191],'P':[9221,9124,9183]}
    keys=['LBXLUH','LBXFSH','LBXSHBG']
    assert list(labs[keys].count())==check[code]
    if code=='L':keys+=['LBDTSTSI']
    else:assert 'LBDTSTSI' not in labs
    d=d.join(labs[keys],validate='1:1').reset_index(drop=True)
    d['M']=d.RIAGENDR.eq(1)&d.age.between(27,78)&d.w.gt(0)
    d['LH']=d.LBXLUH
    d['FSH']=d.LBXFSH
    d['SHBG']=d.LBXSHBG
    d['common']=d.LH.notna()&d.FSH.notna()
    d['morning']=d.PHDSESN.eq(0)
    d['later']=d.PHDSESN.gt(0)
    d['fast8']=d.morning&d.fast.ge(8)
    if code=='L':d['TT']=d.LBDTSTSI;d['ASI']=d.TT*d.LH
    return d
def compare(a,b,design):
    A,p=a;B,q=b
    u=A['mean'];v=B['mean'];df=min(A['df'],B['df'])
    z=t.ppf(.975,df)
    sd=se(q-p,design[1])
    g=q/v-p/u
    m=np.log(v/u)
    sg=se(g,design[1])
    return dict(n_am=A['n'],n_late=B['n'],effective_am=A['n_eff'],effective_late=B['n_eff'],
        am=u,late=v,change=v-u,se=sd,lower=v-u-z*sd,upper=v-u+z*sd,df=df,
        ratio=v/u,ratio_lo=np.exp(m-z*sg),ratio_hi=np.exp(m+z*sg),log_se=sg,
        p=2*t.sf(abs(m)/sg,df)),(df,m,g)
def contrast(a,b,design):
    df=min(a[0],b[0]);z=t.ppf(.975,df)
    g=a[2]-b[2];sg=se(g,design[1])
    m=a[1]-b[1]
    return dict(ratio=np.exp(m),ratio_lo=np.exp(m-z*sg),ratio_hi=np.exp(m+z*sg),df=df,
                log_se=sg,p=2*t.sf(abs(m)/sg,df))
def frame(code,d):
    des=cluster_design(d)
    labs=['LH','FSH','SHBG']+(['TT','ASI'] if code=='L' else [])
    for mode in ['age','both','none']:
        for window in ['fast8','all_am','common','geometric','no_history','later_afternoon','later_evening']:
            if window.startswith('later_') and code!='P':continue
            use=d.M.copy()
            am=d.morning if window=='all_am' else d.fast8
            pm=d.later
            if window in ['common','geometric']:use&=d.common
            if window=='no_history':use&=d.DIQ010.eq(2)&d.MCQ220.eq(2)
            if window.startswith('later_'):pm=d.PHDSESN.eq(1 if window.endswith('afternoon') else 2)
            base=dict(cycle=code,match=mode,comparison=window)
            info={}
            for lab in labs:
                val=d[lab]
                if window=='geometric':
                    assert (val[use].dropna()>0).all()
                    val=np.log(val)
                a,b=[estimate(d,des,d.w,val,use&mask,mode,targets) for mask in [am,pm]]
                if window=='geometric':
                    for r,q in (a,b):
                        r['mean']=np.exp(r['mean']);q*=r['mean']
                s,info[lab]=compare(a,b,des)
                yield dict(**base,analyte=lab,**s)
            yield dict(**base,analyte='LH_change_relative_to_FSH',**contrast(info['LH'],info['FSH'],des))
def main(folder=None):
    res=[]
    for z in ('P','L'):
        d=load(z,folder)
        res+=list(frame(z,d))
    df=pd.DataFrame(res)
    df.to_csv(root/'results.csv',index=False,float_format='%.9g')
    print(df.loc[df.match.isin(['age','both'])&df.comparison.eq('fast8'),
        ['cycle','match','analyte','n_am','n_late','am','late','ratio','ratio_lo','ratio_hi','p']].round(4).to_string(index=False))
if __name__=='__main__':main(sys.argv[1] if len(sys.argv)>1 else None)
