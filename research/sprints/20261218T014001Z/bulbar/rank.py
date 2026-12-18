#!/usr/bin/env python3
"""W08 | Rank discrimination and age sensitivity from public grouped counts.
Uses Python 3.10+ with no packages. See rank.md and W08d in nbs_age.cpp.
"""
from itertools import product
from math import comb, prod, sqrt
from statistics import NormalDist, mean, variance

# All and retained counts by ordered bin. Poorer function first.
# G100 p.29, then Hashizume 2017 Fig. 4 C/E and D/F.
TRIAL=([5,33,49,58,50],[3,23,37,53,49])
BULBAR=([10,15,16,29,41],[7,12,16,27,37])
NORRIS=([46,19,31,15],[37,16,31,15])
# Figure 3 B/C, youngest first.
AGE=([31,26,28,26],[29,25,26,19])


def excluded(bins):
    return [a-b for a,b in zip(*bins)]


def placements(bins):
    # The two vectors contain repeated rank placements corresponding
    # to the grouped count frequencies. No actual joint data are known.
    h=excluded(bins)
    ref=bins[1]
    vh=[(sum(ref[j+1:])+.5*ref[j])/sum(ref) for j,t in enumerate(h) for _ in range(t)]
    vl=[(sum(h[:j])+.5*h[j])/sum(h) for j,t in enumerate(ref) for _ in range(t)]
    assert abs(mean(vh)-mean(vl))<1e-12
    return sorted(vh),sorted(vl)


def delong_pairing():
    # For each status group, sorted equal and opposite pairings bound the
    # covariance of two placement vectors by the rearrangement inequality.
    a=placements(NORRIS)
    b=placements(BULBAR)
    d=mean(a[0])-mean(b[0])
    for rev in [False,True]:
        v=0
        for x,y in zip(a,b):
            v+=variance([i-j for i,j in zip(x,sorted(y,reverse=rev))])/len(x)
        w=NormalDist().inv_cdf(.975)*sqrt(v)
        print(f'NBS minus ALSFRS-R {d:.6f} | reverse {rev} | SE {sqrt(v):.6f}'
              f' | approximate interval {d-w:.6f} to {d+w:.6f}')


def age_binary():
    sizes=AGE[0]
    h=excluded(AGE)
    den=prod(comb(i,j) for i,j in zip(sizes,h))
    nupper=sum(NORRIS[0][2:])
    top=count=0
    for t in product(*(range(c+1) for c in AGE[1][:3])):
        g=(*t,nupper-sum(t))
        if not 0<=g[3]<=AGE[1][3]:
            continue
        count+=1
        mass=prod(comb(i-k,j) for i,j,k in zip(sizes,h,g))
        top=max(top,mass)
    marginal=comb(sum(sizes)-nupper,sum(h))/comb(sum(sizes),sum(h))
    print(f'Binary marginal tail {marginal:.8f} | compatible tables {count}'
          f' | maximum age-conditioned tail {top/den:.8f}')
    print(f'Bonferroni x3 for choice of NBS boundary only {3*top/den:.8f}')


def independent_tail_check():
    # A hypothetical age-by-score table attaining the unrestricted upper
    # bound found by nbs_age.cpp. It is a mathematical sensitivity scenario.
    example=[[7,18,6,0],[0,1,25,0],[13,0,0,15],[26,0,0,0]]
    assert list(map(sum,example))==AGE[0]
    assert list(map(sum,zip(*example)))==NORRIS[0]
    # Convolve exact stratum-specific rank distributions, retaining tails.
    totals={0:1}
    for row,k in zip(example,excluded(AGE)):
        new={}
        for cells in product(*(range(min(k,x)+1) for x in row)):
            if sum(cells)!=k:
                continue
            ways=prod(comb(n,c) for n,c in zip(row,cells))
            add=sum(c*r for c,r in zip(cells,[0,65,115,161]))
            for old,weight in totals.items():
                if old+add<=195:
                    new[old+add]=new.get(old+add,0)+ways*weight
        totals=new
    den=prod(comb(i,j) for i,j in zip(AGE[0],excluded(AGE)))
    assert sum(totals.values())==206105842800
    print(f'Direct convolution at stress maximum {sum(totals.values())/den:.10f}')


def main():
    for name,bins in [('06DB',TRIAL),('111 ALSFRS-R',BULBAR),('111 NBS',NORRIS),
                      ('111 age, oldest first',[x[::-1] for x in AGE])]:
        print(f'{name}: excluded {excluded(bins)} | grouped AUC {mean(placements(bins)[0]):.6f}')
    for name,bins,k in [('ALSFRS-R',BULBAR,4),('NBS',NORRIS,2)]:
        selected=sum(bins[0][:k])
        caught=sum(excluded(bins)[:k])
        print(name,'selected',selected,'including excluded',caught)
    delong_pairing()
    age_binary()
    independent_tail_check()


if __name__=='__main__':
    main()
