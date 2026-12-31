"""Independent checks of the missing-group calculation. No study data required."""
from itertools import product
from fractions import Fraction
import numpy as np
from ancillary import bounds

def test():
    rng=np.random.default_rng(40291)
    for n in range(3,10):
        y=rng.exponential(1,n)+1
        output=list(bounds(y))
        # Exhaust all assignments. Fix the first observation to animal 0 by symmetry.
        vals=[]
        for tail in product(range(3),repeat=n-1):
            labels=(0,)+tail
            ns=np.bincount(labels,minlength=3)
            if min(ns)==0:continue
            means=np.bincount(labels,weights=y)/ns
            vals.append((Fraction(int(max(ns)),int(min(ns))),np.mean(means)))
        assert set(k for k,x in vals)==set(r[0] for r in output)
        for cap in sorted(set(r[0] for r in output)):
            possible=[x for k,x in vals if k<=cap]
            lo=min(r[1] for r in output if r[0]<=cap)
            hi=max(r[2] for r in output if r[0]<=cap)
            assert np.allclose([min(possible),max(possible)],[lo,hi],rtol=1e-12,atol=1e-12)
    print('All three-animal extrema matched brute force, n = 3 through 9.')

if __name__=='__main__':
    assert __debug__
    test()
