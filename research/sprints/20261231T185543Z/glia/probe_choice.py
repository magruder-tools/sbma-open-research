"""Probe-choice and scale checks. Comparisons with a published raster are descriptive."""
from pathlib import Path
import numpy as np
import pandas as pd
import sys
from scipy.stats import trim_mean
from cord_array import status,groups,STAGE
from platform_check import SIX
from chip_reader import polish
from nuclei import save
from cord_panels import contrast,panels

def heat_assignment(out):
    t=pd.read_csv(Path(out)/'heatmap_checks.csv')
    r=t[(t.measure=='adjusted_21arrays')&(t.rule=='all')&(t.denominator=='arithmetic')].copy()
    r['fit_rank']=r.groupby('gene').mean_abs.rank(method='first')
    return r

def candidate_rules(cache,out,t,y):
    r=heat_assignment(out)
    hits=t[t.gene.isin(SIX)].copy()
    assert set(hits.probe)==set(r.probe)
    x=np.load(Path(cache)/'chip_adjusted.npy',allow_pickle=False,mmap_mode='r')
    a,b,_=groups('P')
    idx=np.r_[b,a]
    z=np.stack([polish(x[s:s+w].astype(float)) for s,w in zip(hits.start,hits.oligos)])
    hits['mean_log']=z[:,idx].mean(1)
    hits['sd_log']=z[:,idx].std(1,ddof=1)
    hits['sd_linear']=np.exp2(z[:,idx]).std(1,ddof=1)
    hits['sd_log_full']=z.std(1,ddof=1)
    hits['sd_linear_full']=np.exp2(z).std(1,ddof=1)
    hits['average']=np.exp2(z[:,idx]).mean(1)
    hits['cv']=hits.sd_linear/hits.average
    hits['log_effect']=z[:,a].mean(1)-z[:,b].mean(1)
    hits['original_sd']=y[hits.index][:,idx].std(1,ddof=1)
    hits['name_match']=hits.gene.eq(hits.platform)
    hits.index=np.arange(len(hits))
    h=hits.merge(r[['gene','probe','mean_abs','worst','figure_ratio','ratio','fit_rank']],on=['gene','probe'],validate='1:1')
    assert (h.probe==hits.probe).all()
    save(out,'choice_features',h.drop(columns=['start']))
    rules=['mean_log','average','sd_log','sd_linear','sd_log_full','sd_linear_full','cv',
           'log_effect','original_sd','fit_rank']
    series=[];profiles=[]
    for how,ok in [('name',h.name_match),('detected',h.detected),('detected_name',h.detected&h.name_match),('all',np.ones(len(h),bool))]:
        for rule in rules:
            pick=h[ok].sort_values([rule,'probe'],ascending=[rule=='fit_rank',True]).drop_duplicates('gene')
            assert len(pick)==6
            q=z[pick.index]
            series.append(dict(pool=how,rule=rule,total=len(pick),same_as_plot=(pick.fit_rank==1).sum(),
                ratio=2**(q[:,a].mean()-q[:,b].mean()),**pick.set_index('gene').probe.to_dict()))
            if how=='all' and rule=='fit_rank':
                for j,entry in pick.iterrows():
                    for age,band in STAGE.items():
                        p0,p1,w=groups(age)
                        profiles.append(dict(gene=entry.gene,probe=entry.probe,age=band,
                             **contrast(z[j,p0],z[j,p1])))
                for age,band in STAGE.items():
                    p0,p1,w=groups(age)
                    profiles.append(dict(gene='six',probe='inferred',age=band,
                            **contrast(q[:,p0].mean(0),q[:,p1].mean(0))))
    save(out,'choice_rules',series)
    save(out,'inferred_profiles',profiles)

def normalization(folder,cache,out,t,y,pre):
    g=panels(folder,cache,out)
    a,b,w=groups('P')
    all_p=pre.all(1)
    controls={k:y[t.index[t.probe.eq('AFFX-'+tag+'_3_at')][0]]-y[t.index[t.probe.eq('AFFX-'+tag+'_5_at')][0]]
                  for k,tag in [('gapdh','GapdhMur/M32599'),('actb','b-ActinMur/M12481')]}
    factors={'original':np.zeros(21),'all_geometric':y.mean(0),'median':np.median(y,axis=0),
           'present_geometric':y[all_p].mean(0),'present_median':np.median(y[all_p],axis=0)}
    for cut in [.02,.05,.1]:
        factors['trim_all_'+str(cut)]=np.log2(trim_mean(np.exp2(y),cut,axis=0))
        factors['trim_present_'+str(cut)]=np.log2(trim_mean(np.exp2(y[all_p]),cut,axis=0))
    h=pd.DataFrame(y[t.detected]).groupby(t.loc[t.detected,'gene'].to_numpy()).median()
    v={k:h.loc[sorted(set(g[k])&set(h.index))].mean(0).to_numpy()
       for k in ['six','neuron_control','myelin_control']}
    broad=y[:,a].mean(1)-y[:,b].mean(1)
    qc=[]
    for name,ok in [('all',np.ones(len(t),bool)),('present_all_21',all_p),('primary',t.detected.to_numpy())]:
        r=broad[ok]
        qc.append(dict(group=name,n=len(r),up=(r>0).sum(),fraction_up=(r>0).mean(),median_ratio=2**np.median(r),
            mean_log_ratio=2**r.mean()))
    save(out,'array_shift',qc)
    rows=[];lib=[]
    for name,fac in factors.items():
        one=dict(method=name,ratio_of_scales=2**(fac[a].mean()-fac[b].mean()))
        for k,m in v.items():
            ratio=contrast(m[a]-fac[a],m[b]-fac[b])
            one.update({k+'_'+key:ratio[key] for key in ['ratio','low','high']})
        rows.append(one)
    from array_signals import TAGS
    for i,tag in enumerate(TAGS):
        lib.append(dict(tag=tag,**{k:2**v[i] for k,v in controls.items()},median_log=np.median(y[:,i]),
            all_present_log=y[all_p,i].mean(),trim5_linear=2**factors['trim_all_0.05'][i]))
    save(out,'array_centering',rows)
    save(out,'array_distribution',lib)

def run(folder,cache,out):
    t,y,pre=status(cache)
    candidate_rules(cache,out,t,y)
    normalization(folder,cache,out,t,y,pre)
if __name__=='__main__':
    assert __debug__ and len(sys.argv)==4
    run(*sys.argv[1:])
