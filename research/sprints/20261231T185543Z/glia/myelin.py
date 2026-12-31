"""Supplementary Figure 8. Descriptive caliber matching for the published g-ratios.
Replicate identity is incomplete. No fiber-level hypothesis tests.
"""
from itertools import product
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from nuclei import save,source_sheets

def read(folder,out):
    w=source_sheets(folder)
    parts=[];checks=[]
    for region,key,start in [('ventral_root','S.Fig.8B,C',6),('central','S.Fig.8E,F',5)]:
        sheet=pd.DataFrame(list(w[key].values)[3:])
        for arm,i in [('WT',0),('97Q',start)]:
            t=sheet.iloc[:,i:i+4].copy()
            t.columns=['name','order','area','g']
            t.name=t.name.ffill()
            t=t.dropna(subset=['g']).copy()
            assert not t.isna().any().any() and ((t.g>0)&(t.g<1)&(t.area>0)).all()
            assert not t.duplicated(['area','g']).any()
            assert t.name.nunique()==3
            assert (t.order.diff().dropna().eq(1)|t.order.iloc[1:].eq(1)).all()
            t['region']=region;t['arm']=arm
            t['prefix']=t.name.str.split('-').str[0]
            t['reset']=t.order.eq(1).cumsum().astype(str)
            t['one']='all'
            # Circular geometry proxy. Raw area has no verified physical units.
            t['sheath']=np.sqrt(t.area/np.pi)*(1/t.g-1)
            t['relative']=1/t.g-1
            parts.append(t)
            bins=sheet[[11,12+(arm=='97Q')]].dropna().to_numpy()
            counts=np.diff(np.r_[0,[(t.g<=v).sum() for v in bins[1:,0]]])
            assert np.allclose(counts/len(t)*100,bins[1:,1],atol=1e-5)
            assert bins[0,1]==0 and counts.sum()==len(t)
            for g,p,a in zip(bins[1:,0],bins[1:,1],counts):
                checks.append(dict(region=region,arm=arm,upper=g,reported_pct=p,recovered=a,n=len(t)))
    w.close()
    save(out,'fiber_histograms',checks)
    d=pd.concat(parts,ignore_index=True)
    assert len(d)==1211 and d.shape[0]==sum(v['recovered'] for v in checks)
    return d

def pair(x,y,cap):
    delta=np.abs(np.log(x.area.to_numpy()[:,None]/y.area.to_numpy()))
    # First maximize the number in range, then minimize absolute log distance.
    ok=delta<=np.log(cap)
    penalty=1+max(len(x),len(y))*np.log(cap)
    p,q=linear_sum_assignment(np.where(ok,delta,penalty))
    keep=ok[p,q]
    a=x.iloc[p[keep]];b=y.iloc[q[keep]]
    assert len(a)==len(b) and len(a)>0
    return dict(wt_n=len(x),q_n=len(y),pairs=len(a),
        mean_abs_log_area=delta[p[keep],q[keep]].mean(),
        log_area_diff=np.log(b.area).mean()-np.log(a.area).mean(),
        g_control=a.g.mean(),g_expanded=b.g.mean(),difference=b.g.mean()-a.g.mean(),
        median_difference=b.g.median()-a.g.median(),larger=np.mean(b.g.to_numpy()>a.g.to_numpy()),
        thickness_proxy_ratio=b.sheath.mean()/a.sheath.mean(),relative_ratio=b.relative.mean()/a.relative.mean())

def all_checks(folder,out):
    d=read(folder,out)
    blocks=[];allpairs=[];rows=[];bands=[]
    for region,v in d.groupby('region'):
        for definition in ['name','prefix','reset','one']:
            ws,qs=[t.groupby(definition) for t in [v[v.arm=='WT'],v[v.arm=='97Q']]]
            for arm,frame in [('WT',ws),('97Q',qs)]:
                for label,f in frame:
                    blocks.append(dict(region=region,definition=definition,arm=arm,label=label,n=len(f),
                       area25=f.area.quantile(.25),area50=f.area.median(),area75=f.area.quantile(.75),
                       mean_g=f.g.mean(),median_g=f.g.median(),sd=f.g.std(),g_lower=f.g.quantile(.25),
                       g_upper=f.g.quantile(.75),number_restarts=(f.order==1).sum(),
                       first_number=int(f.order.iloc[0]),last_number=int(f.order.iloc[-1]),
                       raw_thickness_proxy=f.sheath.mean(),relative=f.relative.mean()))
            for cap in [1.05,1.1,1.25]:
                joints=[]
                for (label,x),(lbl,y) in product(ws,qs):
                    checked=pair(x,y,cap)
                    r=dict(region=region,definition=definition,cap=cap,wt=label,q=lbl,**checked)
                    allpairs.append(r);joints.append(r)
                z=pd.DataFrame(joints)
                table=z.pivot(index='wt',columns='q',values='difference')
                assert table.notna().all().all()
                omit=[]
                for i,j in product(table.index,table.columns):
                    if min(table.shape)>1:omit.append(table.drop(index=i,columns=j).to_numpy().mean())
                rows.append(dict(region=region,definition=definition,cap=cap,wt_blocks=ws.ngroups,q_blocks=qs.ngroups,
                    raw_g_control=ws.g.mean().mean(),raw_g_expanded=qs.g.mean().mean(),
                    raw_difference=qs.g.mean().mean()-ws.g.mean().mean(),matched_difference=z.difference.mean(),
                    smallest=z.difference.min(),largest=z.difference.max(),
                    omitted_min=min(omit) if omit else None,omitted_max=max(omit) if omit else None,
                    matched_median_difference=z.median_difference.mean(),mean_larger=z.larger.mean(),
                    smallest_n=z.pairs.min(),largest_n=z.pairs.max(),mean_abs_log_area=z.mean_abs_log_area.mean(),
                    average_log_area_diff=z.log_area_diff.mean(),proxy_ratio=z.thickness_proxy_ratio.mean(),
                    min_proxy=z.thickness_proxy_ratio.min(),max_proxy=z.thickness_proxy_ratio.max(),
                    mean_relative_ratio=z.relative_ratio.mean()))
        # Descriptive caliber profile in the common part of pooled quintiles.
        for i,f in v.groupby(pd.qcut(v.area,5,labels=False)):
            for arm,a in f.groupby('arm'):
                bands.append(dict(region=region,quintile=i+1,arm=arm,n=len(a),blocks=a.name.nunique(),
                    min_area=f.area.min(),max_area=f.area.max(),median_area=a.area.median(),
                    g=a.g.mean(),block_equal=a.groupby('name').g.mean().mean(),median=a.g.median()))
    save(out,'fiber_groups',blocks)
    save(out,'fiber_matched',allpairs)
    save(out,'fiber_summary',rows)
    save(out,'fiber_sizes',bands)

if __name__=='__main__':
    assert __debug__ and len(sys.argv)==3
    all_checks(*sys.argv[1:])
