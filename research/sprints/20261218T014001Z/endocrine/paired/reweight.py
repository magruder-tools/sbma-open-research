"""H02c. Holding the component moments fixed, compare paired and independent US profiles.
Purely illustrative calibration exercise. No record construction or patient files.
"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from community import dataset,calibrate,cluster_design
from identity import arms,put
import numpy as np
def target_populations():
    return [('Italy_case',57.3,10.2,27,78),('Italy_control',57.3,10.2,27,78),
            ('Japan_case',53.8,10.7,27,78),('Japan_control',54.5,10.1,27,78)]
def independent(x,y,w,c):
    # Draw testosterone and LH independently with replacement, exactly integrating out the latter.
    a=np.argsort(y)
    q=np.r_[0.,np.cumsum(w[a])]
    return float(w @ (1.-q[np.searchsorted(y[a],c/x,'right')]))
def stratified(x,y,w,band,c):
    total=0
    for b in np.unique(band):
        m=band==b
        a=w[m].sum()
        if a>0:total+=a*independent(x[m],y[m],w[m]/a,c)
    return total
def features(a,u,v):
    q=(a-u)/v
    return np.stack([q,q*q-1],axis=1)
def summarize(w,x,y,age):
    u=x*y
    sd=lambda z:np.sqrt(np.dot(w,(z-np.dot(w,z))**2))
    paired=np.dot(w,u>138);ind=independent(x,y,w,138)
    assert abs(1-w.sum())<1e-8
    return dict(mean=np.dot(w,u),sd=sd(u),mean_if_broken=(w @ x)*(w @ y),
        corr=(np.dot(w,u)-(w @ x)*(w @ y))/(sd(x)*sd(y)),T=w @ x,T_sd=sd(x),LH=w @ y,LH_sd=sd(y),
        age=w @ age,sd_age=sd(age),paired_rate=paired,independent_rate=ind,
        within_age_decade_rate=stratified(x,y,w,age//10,138),excess=paired-ind)
def test(d):
    for label,mu,sg,lo,hi in target_populations():
        g=arms[label]
        q=d.M&d.age.between(lo,hi)
        for restriction in ['all','no_rx','case_range','in_range_TLH','fasting_morning','reported_range_sample_sd']:
            if restriction.startswith('case') or restriction.startswith('reported'):
                if label!='Italy_case':continue
                m=q&d.Tnm.between(6.79,41.88)&d.LH.between(1.97,25.5)
            elif restriction=='in_range_TLH':
                if label!='Italy_control':continue
                m=q&d.Tnm.between(10,29)&d.LH.between(1,8)
            elif restriction=='no_rx':m=q&d.RXQ033.eq(2)
            elif restriction=='fasting_morning':m=q&d.PHDSESN.eq(0)&(d.fast>=8)
            else:m=q
            x,y,age,w=[v[m].to_numpy() for v in (d.Tnm,d.LH,d.age,d.w)]
            f=np.sqrt((g.n-1)/g.n) if restriction=='reported_range_sample_sd' else 1.
            aq=features(age,mu,sg*f)
            hormones=np.column_stack([features(x,g.t,g.st*f),features(y,g.l,g.sl*f)])
            for model in ['age','means','means_sd']:
                if model=='age':a=aq
                if model=='means':a=np.column_stack([aq,hormones[:,[0,2]]])
                if model=='means_sd':a=np.column_stack([aq,hormones])
                info=dict(label=label,restriction=restriction,model=model,n=len(x),status='failed',eff_n='',max_weight='')
                try:
                    with np.errstate(divide='raise',over='raise',invalid='raise'):
                        p=calibrate(w,a,tol=1e-8)
                    assert np.max(np.abs(p @ a))<1e-6
                    eff=1/(p @ p);mx=p.max()
                    info.update(status='pass' if eff>=100 and mx<=.05 else 'weak',eff_n=eff,max_weight=mx)
                    info.update(summarize(p,x,y,age))
                except (ArithmeticError,np.linalg.LinAlgError,RuntimeError,ValueError):pass
                yield info
if __name__=='__main__':
    put('reweight',test(dataset(sys.argv[1] if len(sys.argv)>1 else None)))
