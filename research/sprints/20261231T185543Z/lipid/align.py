"""All admissible cross-panel layouts under explicit per-axis tolerances."""
from itertools import product, permutations
import numpy as np

def ties(P,Q):
    """All assignments Q -> P that preserve the outcome and group."""
    blocks=[np.where(P[:,1]==y)[0] for y in np.unique(P[:,1])]
    targets=[np.where(Q[:,1]==P[g[0],1])[0] for g in blocks]
    assert all(len(a)==len(b) for a,b in zip(blocks,targets))
    for perm in product(*(permutations(h) for h in targets)):
        idx=np.empty(len(P),int)
        for g,v in zip(blocks,perm):
            idx[g]=v
        yield idx

def possible(b,c,seen,cap):
    # b and c measure the same follow-up S1P on their shared cases.
    # 'seen' is the number of people of this color in Table 2, whether they had FVC or not.
    candidates=[np.flatnonzero(abs(c-x)<=2*cap) for x in b]
    order=sorted(range(len(b)),key=lambda k:len(candidates[k]))
    idx=np.full(len(b),-1)
    def visit(i,used,gaps):
        if i==len(order):
            yield idx.copy()
            return
        row=order[i]
        for k in candidates[row]:
            if k in used:continue
            idx[row]=k
            yield from visit(i+1,used|{k},gaps)
        idx[row]=-1
        if gaps>0:
            yield from visit(i+1,used,gaps-1)
    yield from visit(0,set(),seen-len(c))

def layouts(panels,sign,cap):
    A,B,C,D=[x[x[:,2]==sign] for x in panels]
    assert len(A)==len(B)==len(C)==len(D)
    seen=12 if sign==-1 else 9
    for idx in possible(B[:,0],C[:,0],seen,cap):
        keep=idx!=-1
        j=idx[keep]
        b,c=B[keep,0],C[j,0]
        same_low=np.maximum(b,c)-cap
        same_high=np.minimum(b,c)+cap
        for left,right in product(ties(B,A),ties(C,D)):
            a=A[left[keep],0]
            d=D[right[j],0]
            # Is any true S1 within error cap of b,c AND within 2*cap of a+d?
            if np.any(np.maximum(same_low,a+d-2*cap)>np.minimum(same_high,a+d+2*cap)):continue
            yield np.column_stack([a,b,c,d,B[keep,1],C[j,1],B[keep,2]])

def both(panels,cap):
    for slow,fast in product(layouts(panels,-1,cap),layouts(panels,1,cap)):
        yield np.vstack([slow,fast])
