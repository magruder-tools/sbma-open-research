"""Alternative log-scale summaries across the entire chip for the date audit.
Matches chip_reader.polish. Vectorize groups sharing probe count.
"""
from pathlib import Path
import sys
import numpy as np
from chip_reader import polish
from cord_array import status

def multi(arr):
    n,w,m=arr.shape
    x=arr.copy()
    output=np.zeros((n,m))
    ix=np.arange(n)
    u=np.zeros((n,w));v=np.zeros((n,m))
    tot=np.zeros(n);old=np.zeros(n)
    for it in range(10):
        h=np.median(x,axis=2);u+=h;x-=h[:,:,None]
        h=np.median(v,axis=1);v-=h[:,None];tot+=h
        h=np.median(x,axis=1);v+=h;x-=h[:,None,:]
        h=np.median(u,axis=1);u-=h[:,None];tot+=h
        new=np.abs(x).sum((1,2))
        done=(new==0)|(abs(new-old)<.01*new)|(it==9)
        output[ix[done]]=tot[done,None]+v[done]
        if done.all():break
        ok=~done
        old=new[ok];tot=tot[ok];ix=ix[ok]
        x=x[ok];u=u[ok];v=v[ok]
    return output

def whole(cache):
    t,y,pre=status(cache)
    flags=np.load(Path(cache)/'chip_best.npy',allow_pickle=False)
    x=np.load(Path(cache)/'chip_adjusted.npy',mmap_mode='r',allow_pickle=False)
    assert len(flags)==len(x)==t.oligos.sum()
    rng=np.random.default_rng(5384)
    outputs={}
    for label,keep in [('full',np.ones(len(flags),bool)),('assigned',flags)]:
        z=np.full(y.shape,np.nan)
        counts=np.add.reduceat(keep.astype(int),t.start.to_numpy())
        if label=='assigned':assert np.array_equal(counts,t.unique_best)
        starts=np.cumsum(counts)-counts
        arr=x[keep].astype(float)
        for n in sorted(set(counts)):
            if n<1:continue
            ids=np.flatnonzero(counts==n)
            rows=starts[ids,None]+np.arange(n)
            for a in range(0,len(ids),2048):
                z[ids[a:a+2048]]=multi(arr[rows[a:a+2048]])
            sample=rng.choice(len(ids),min(len(ids),40),replace=False)
            for i in sample:assert np.allclose(z[ids[i]],polish(arr[rows[i]]),atol=1e-10,rtol=0.)
        outputs[label]=z
        print(label,np.isfinite(z).all(axis=1).sum(),flush=True)
    mask=t.oligos==t.unique_best
    assert np.allclose(outputs['full'][mask],outputs['assigned'][mask])
    np.savez_compressed(Path(cache)/'full_summary.npz',**outputs)

if __name__=='__main__':
    assert __debug__ and len(sys.argv)==2
    whole(*sys.argv[1:])
