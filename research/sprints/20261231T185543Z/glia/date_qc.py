"""Compare clock dates for endogenous and named control signals from the public arrays."""
import sys,itertools,re
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import rankdata,spearmanr
from cord_array import status,TAGS
from nuclei import save

def groups(t):
    idx={}
    for i in t.index[t.probe.str.startswith('AFFX-')]:
        p=t.probe[i]
        m=re.fullmatch(r'AFFX-(.+)[-_]([35])(_s)?_at',p)
        if not m:continue
        family=m.group(1)
        if 'Mur/' in family:tag='endogenous'
        elif family.startswith(('Bio','Cre','r2-Ec','r2-P1')):tag='bio_cre'
        elif family.startswith(('Dap','Lys','Thr','Phe','r2-Bs')):tag='dap_lys_phe_thr'
        elif family=='TrpnX':tag='trpn'
        else:raise ValueError(family)
        idx.setdefault((tag,family),{})[m.group(2)]=i
    for (tag,name),z in idx.items():
        assert set(z)==set('35')
        yield tag,name,z['5'],z['3']

def main(cache,out):
    t,y,pre=status(cache)
    f=pd.read_csv(Path(out)/'scan_dates.csv')
    assert f.name.tolist()==TAGS
    z=pd.read_csv(Path(out)/'position_libraries.csv')
    pivot=z.pivot(index=['measure','group'],columns='tag',values='centered_log')[TAGS]
    base=pivot.loc['adjusted','far3000'].to_numpy()
    results=[];allq=[]
    a,b,c=[f.day.eq(k).to_numpy() for k in 'ABC']
    def report(v,kind,method,category,name,count=None,det=None):
        assert len(v)==21 and np.isfinite(v).all()
        low=(v[c][:,None]<v[~c][None,:]).mean()
        rho=lambda t:spearmanr(v,t).statistic if np.ptp(v)>0 else None
        results.append(dict(measure=method,summary=kind,category=category,key=name,n=count,
             pair_present_out_of_21=det,A=2**v[a].mean(),B=2**v[b].mean(),C=2**v[c].mean(),
             C_vs_A=2**(v[c].mean()-v[a].mean()),C_vs_B=2**(v[c].mean()-v[b].mean()),
             C_lower=low,rank_min=rankdata(v)[c].min(),rank_max=rankdata(v)[c].max(),rho964=rho(base)))
        allq.append(dict(measure=method,summary=kind,category=category,key=name,**dict(zip(TAGS,v))))
    def logged(v):return np.log2(np.asarray(v,dtype=float))
    n=pd.read_csv(Path(out)/'position_summary.csv').groupby('group').n.first()
    for (scale,key),values in pivot.iterrows():
        report(values.to_numpy(),'far_near_centered',scale,'position',key,n[key])
    for file,columns in [('chip_background',['mu','sd','lambda_exp','median_pm']),
                         ('chip_audit',['present','marginal','absent'])]:
        info=pd.read_csv(Path(out)/(file+'.csv')).set_index('tag').loc[TAGS]
        for name in columns:report(logged(info[name]),'level',file,'global',name)
    with np.load(Path(cache)/'full_summary.npz',allow_pickle=False) as z:full=z['full']
    for method,arr in [('submitted',y),('full',full)]:
        families={}
        for tag,name,far,near in groups(t):
            x=arr[far]-arr[near]
            total=(arr[far]+arr[near])/2
            calls=(pre[far]&pre[near]).sum()
            for mode,v in [('5to3',x),('pair_level',total)]:
                report(v,mode,method,tag,name,1,calls)
                families.setdefault((mode,tag,'all'),[]).append(v)
                if calls>=18:families.setdefault((mode,tag,'well_detected'),[]).append(v)
        for (mode,tag,subset),values in families.items():
            report(np.mean(values,axis=0),mode,method,tag,'average_'+subset,len(values))
    save(out,'date_quality',results)
    pd.DataFrame(allq).to_csv(Path(cache)/'date_qc.tsv.gz',sep='\t',index=False)
if __name__=='__main__':
    assert __debug__ and len(sys.argv)==3
    main(*sys.argv[1:])
