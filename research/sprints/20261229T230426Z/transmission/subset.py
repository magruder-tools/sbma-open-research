"""Deletion sensitivity for unknown membership and complete testing in two regions."""
from common import *
from pairing import binary, allocations
from figures import frequencies,N

def region_complete():
    # The Fig 2 inset implies 35/37 with >=1 proximal >5%, and 15/35 distal.
    # Under nesting, 35 with both proximal results and 32 with both distal.
    # Of the 35 positives, at most 2 lie in the 2 missing Del records.
    # Analogously, at most 3 of 15 distal positives can lie outside those with both.
    return set().union(*(binary(35,32,a,b) for a in range(33,36) for b in range(12,16)))

def summarize(k,rem):
    # Each paired table encodes population size 40. Allocate omitted people
    # to the two discordant strata, concordant pairs and people without a pair.
    sol=set()
    for n,l,r,pp,nn in k:
        for a,b,c,d in allocations(rem,(l,r,pp+nn,40-n)):
            m=n-a-b-c
            if m:
                sol.add((m,l-a,r-b))
    mn=min(l-r for m,l,r in sol)
    assert mn==min(l-r-min(rem,l)+max(0,rem-40+r) for m,l,r,pp,nn in k)
    return dict(retained=40-rem,paired_min=min(m for m,l,r in sol),paired_max=max(m for m,l,r in sol),
                first_only_min=min(l for m,l,r in sol),second_only_max=max(r for m,l,r in sol),
                net_count_min=mn,net_count_max=max(l-r for m,l,r in sol),
                net_share_min=min((l-r)/m for m,l,r in sol),paired_p_max=max(signp(l,r) for _,l,r in sol))

def run(root,out):
    df=frequencies(article(root,13325735))
    results=[]
    for a in ('Del','Trap'):
        for b in ('ADM','APB'):
            for i,level in enumerate([5,10]):
                k=binary(N[a],N[b],df[a][i][2],df[b][i][2])
                for r in [0,1,2,3,5,10,13]:
                    results.append(dict(comparison=a+'_'+b,threshold=level,**summarize(k,r)))
    for desc,k in [('regions_at_least_one_each',binary(37,35,35,15)),
                   ('regions_all_four',region_complete())]:
        for r in [0,1,2,3,5,10,13]:
            results.append(dict(comparison=desc,threshold=5,**summarize(k,r)))
    save(out,'subset',results)
if __name__=='__main__':run(*inputs())
