#!/usr/bin/env python3
"""W14 | Score sensitivity in reported group means. Python 3.10+.
No survey items, proprietary software or participant-level data.
"""
from itertools import product
from math import sqrt

# Ordered as in the US tables, with the two role scales abbreviated.
NAMES=('Physical function','Physical role','Bodily pain','General health',
       'Vitality','Social function','Emotional role','Mental health')
A=(29,36,48,43,45,44,46,49)
H=(51,50,50,50,52,51,51,51)
MA=(34.3,52.2)
MH=(50,51)
# Public coefficients. See mental.md for source-specific limitations.
# V1 equations 1 and 2 in PMC6444470, consistent with rounded USA
# columns in PMC6571102 Tables 4, 5 and PMC3582698 Table 6.
W=((.42402,.35119,.31754,.24954,.02877,-.00753,-.19206,-.22069),
   (-.22999,-.12329,-.09731,-.01571,.23534,.26876,.43407,.48581))
U=((.43,.32,.33,.32,.04,-.05,-.17,-.32),
   (-.24,-.12,-.14,-.13,.19,.30,.43,.58))
F=((.20,.31,.23,.20,.13,.11,.03,-.03),
   (-.02,.03,.04,.10,.29,.14,.20,.35))
B=((.33,.27,.27,.26,.10,.05,-.03,-.12),
   (-.09,-.01,-.03,-.03,.20,.27,.35,.45))
# US general-population 2005-06, 1998 norm scores. PMC3582698 Table 4.
US=(50.68,49.47,50.66,50.10,53.71,51.37,51.44,54.27)
D=tuple(a-h for a,h in zip(A,H))

def dot(u,v):
    assert len(u)==len(v)
    return sum(x*y for x,y in zip(u,v))

def calc(w,x):
    return 50+dot(w,[z-50 for z in x])

def bounds(w,d,step):
    # Independent rounding of both T-score profiles to whole points.
    # Optional error +/-step on each weight, inclusive.
    pairs=[[a*b for a,b in product([r-step,r+step],[z-1,z+1])]
           for r,z in zip(w,d)]
    return sum(map(min,pairs)),sum(map(max,pairs))

def show(label,*z):
    print(label,*(round(t,6) for t in z))

def study():
    p,m=W
    show('eight differences',*D)
    show('M contributions',*(x*y for x,y in zip(m,D)))
    show('M first four, later four',dot(m[:4],D[:4]),dot(m[4:],D[4:]))
    show('M from PF and RP, with score and .005 coefficient error limits',
         dot(m[:2],D[:2]),*bounds(m[:2],D[:2],.005))
    show('largest remaining M gap after removing PF and RP contributions',
         MA[1]+.05-MH[1]+.5-bounds(m[:2],D[:2],.005)[0])
    for label,w in [('standard',W),('NHMS ortho',U),('Farivar',F),('NHMS oblique',B)]:
        for name,v in zip(('P','M'),w):
            show(label+' '+name+' SBMA, male comparison, difference, conservative range',
                 calc(v,A),calc(v,H),dot(v,D),*bounds(v,D,.005))
    show('four positive M inputs, group means and gap, unweighted',
         sum(A[4:])/4,sum(H[4:])/4,sum(D[4:])/4)
    show('if 4/57 missing, their needed mean to close the four-domain gap, centers and favorable rounding',
         *(sum(H[4:])/4-h+53/4*(-sum(D[4:])/4-2*h) for h in [0,.5]))
    show('US 2005-06 calculated, printed, deviations',
         *(calc(t,US) for t in W),49.22,53.78,
         *(calc(t,US)-z for t,z in zip(W,(49.22,53.78))))
    # Japanese trial with an extra role/social component as negative control.
    # Linear arithmetic only, no assertion of equal modeling, units or norming.
    j=(-.56,2,6.39,3.09,2.36,-2.12,-.05,-2.53)
    show('MEXPRESS nontransfer check, US-style weighted vs reported contrast',
         dot(p,j),dot(m,j),2.91,.71)
    # Rounded columns of Ware scoring in Table 6.
    for a,b in zip(W,((.42,.35,.32,.25,.03,-.01,-.19,-.22),
                      (-.23,-.12,-.10,-.02,.24,.27,.43,.49))):
        assert max(abs(x-y) for x,y in zip(a,b))<.00501

if __name__=='__main__':
    study()
