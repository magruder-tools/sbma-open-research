"""A separate functional readout. Descriptive mouse-level robustness of Iida Figure 9F–G."""
import sys,itertools
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import ttest_ind
from nuclei import source_sheets,save

def load_processes(folder):
    w=source_sheets(folder)
    data=[]
    key=['arm','mouse','cell','process']
    for name,tab in [('events','Fig.9F'),('area','Fig.9G')]:
        r=list(w[tab].values)
        arms=[]
        for arm,col in [('control',0),('AR97Q',6)]:
            t=pd.DataFrame(r[5:]).iloc[:,col:col+5]
            t.columns=['mouse','cell','process',name,'printed']
            t[['mouse','cell']]=t[['mouse','cell']].ffill()
            t=t.dropna(subset=[name]).copy()
            t['arm']=arm
            t[['mouse','cell','process']]=t[['mouse','cell','process']].astype(int)
            assert not t.duplicated(key).any()
            assert np.array_equal(t.process,t.groupby(['mouse','cell']).cumcount()+1)
            g=t.groupby('mouse')
            assert g.ngroups==5 and np.allclose(g[name].mean(),g.printed.first())
            arms.append(t[key+[name]])
        data.append(pd.concat(arms))
    w.close()
    z=data[0].merge(data[1],on=key,how='outer',validate='1:1')
    assert not z.isna().any().any() and (z.events>=0).all() and (z.area>=0).all()
    return z

def units(z):
    group=['arm','mouse']
    t=z.groupby(group).agg(processes=('process','size'),cells=('cell','nunique'),events=('events','mean'),
                       area=('area','mean'),median_events=('events','median'),median_area=('area','median'))
    y=z.groupby(group+['cell'])[['events','area']].mean().groupby(level=group).mean().add_prefix('cell_equal_')
    t=t.join(y)
    t['area_per_event']=t.area/t.events
    return t

def exact(a,b):
    x=np.r_[a,b]
    k=len(a)
    combos=np.array(list(itertools.combinations(range(len(x)),k)))
    pos=x[combos].sum(axis=1)
    diff=pos/k-(x.sum()-pos)/len(b)
    return np.mean(abs(diff)>=abs(a.mean()-b.mean())-1e-10)

def compare(t,name):
    a=t.loc['AR97Q',name].to_numpy()
    b=t.loc['control',name].to_numpy()
    d=[np.delete(a,i).mean()-np.delete(b,j).mean() for i in range(5) for j in range(5)]
    loo=np.array([np.delete(a,i).mean()/np.delete(b,j).mean() for i in range(5) for j in range(5)])
    return dict(outcome=name,control=b.mean(),AR97Q=a.mean(),ratio=a.mean()/b.mean(),difference=a.mean()-b.mean(),
        AR_larger_pairs=np.sum(a[:,None]>b[None,:]),equal_var_P=ttest_ind(a,b,equal_var=True).pvalue,
        welch_P=ttest_ind(a,b,equal_var=False).pvalue,permutation_P=exact(a,b),
        omit_one_each_min=min(d),omit_one_each_max=max(d),omit_ratio_min=loo.min(),omit_ratio_max=loo.max())

def check(folder,out):
    z=load_processes(folder)
    t=units(z)
    assert t.loc['AR97Q','cells'].sum()==25 and t.loc['AR97Q','processes'].sum()==108
    assert t.loc['control','cells'].sum()==20 and t.loc['control','processes'].sum()==69
    estimates=[compare(t,k) for k in ['events','area','cell_equal_events','cell_equal_area','median_events','median_area','area_per_event']]
    assert np.allclose([r['equal_var_P'] for r in estimates[:2]],[.01716366557,.03769806420],atol=1e-8)
    # Retain all five mice. If a whole cell with one process was left out, enumerate which one.
    smaller=[]
    group=z.groupby(['arm','mouse','cell']).process.transform('count')
    for j,row in z.loc[(group==1)&z.arm.eq('AR97Q')].iterrows():
        v=units(z.drop(index=j))
        assert len(v)==10 and v.loc['AR97Q','cells'].sum()==24 and v.loc['AR97Q','processes'].sum()==107
        for label in ['events','area']:
            r=compare(v,label)
            smaller.append(dict(mouse=row.mouse,cell=row.cell,**r))
    save(out,'mouse_means',t.reset_index())
    save(out,'mouse_calcium',estimates)
    save(out,'caption_sensitivity',smaller)

if __name__=='__main__':
    assert __debug__ and len(sys.argv)==3
    check(*sys.argv[1:])
