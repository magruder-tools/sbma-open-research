#!/usr/bin/env python3
"""W11c/h | Failed comparison using Huggett Figure 3A/B.
These readings do not demonstrate matched denominators. See domains_checks.md.
"""
from math import sqrt

# From 677 x 271 PMC image, approximate y coordinates growing down.
# Panel A, lower limb, trunk, upper limb, bulbar, breathing.
a_y=[100.8,96.,90.,88.5,87.]
a_width=[5.7,3.6,5.,4.,7.]
# Panel B, item positions in each domain, left to right.
b_y=[[104.,105.],[101.1,102.65,104.95,92.5],[97.1,93.7],
     [98.5,95.9,95.1,93.,92.5],[95.]]
b_width=[[7.,8.5],[10.5,10.,10.5,4.],[6.5,8.5],[8.,5.,8.5,5.,8.],[7.]]
# Pixel spans of center-to-center caps, 2 SE assumed. Scales differ.
a_se=[j*len(k)/199 for j,k in zip(a_width,b_width)]


def r(x,s):
    q=sum(i*i for i in x)
    return (s*s-q)/(sum(x)**2-q)


if __name__=='__main__':
    va=[(82-p)*len(g)/99.5 for p,g in zip(a_y,b_y)]
    vb=[sum((88-x)/93.5 for x in g) for g in b_y]
    for panel,v in [('A',va),('B',vb)]:
        print(panel,'mean sum',round(sum(v),3),'trunk and lower',round(sum(v[:2]),3),
              'breathing',round(v[-1],3))
    for n in [157,180,200,229]:
        print(f'Assumed n={n}, r full {r(a_se,2.4/sqrt(n)):.4f},'
              f' trunk and lower {r(a_se[:2],1.5/sqrt(n)):.4f}')
    for j,g in zip(a_width[:-1],b_width[:-1]):
        # Two opposite half-pixel moves per bar width, then one pixel.
        # These are example perturbations, not exhaustive rounding bounds.
        vals=[r([(x-z)/187 for x in g],(j+z)*len(g)/199) for z in [-1,-.5,0,.5,1]]
        print('Within domain, width shift A vs B:',[round(v,3) for v in vals])
