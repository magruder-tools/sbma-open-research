"""Common panel definitions, animal-level comparisons and diagnostic checks."""
import numpy as np
from platform_check import SIX
from transfer import eligible_controls
from references import reference
from calcium import exact

def panels(folder,cache,out):
    t=reference(cache)
    sets=eligible_controls(folder,cache,out,t)
    p={'six':SIX,'ion':SIX[:3],'synaptic':SIX[3:]}
    for name in ['neuron_control','myelin_control','top20','three_sources','longer','myelin_spinal']:
        p[name]=[g for g in t.loc[sets[name],'key'] if g not in SIX or name=='top20']
    p['other_top']=[g for g in p['top20'] if g not in SIX]
    p['identity']=['Sox10','Olig2','Apc','Mog','Pdgfra']
    for name,g in p.items():assert len(g)==len(set(g)) and len(g)>0
    return p

def contrast(v,w):
    # v and w each contain log2 values for three independent biological samples.
    a,b=np.asarray(v,float),np.asarray(w,float)
    assert len(a)==len(b)==3 and np.isfinite(np.r_[a,b]).all()
    d=a.mean()-b.mean()
    omit=((a.sum()-a[:,None])-(b.sum()-b[None,:]))/2
    return dict(log2=d,ratio=2**d,low=2**omit.min(),high=2**omit.max(),
        higher=(a[:,None]>b[None,:]).sum(),arrangement_p=exact(a,b))
