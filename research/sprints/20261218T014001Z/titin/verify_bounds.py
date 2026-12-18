"""Independent arithmetic for U01. Only reads small aggregate tables."""
from pathlib import Path
from math import log,exp
from csv import DictReader
from decimal import Decimal as D, getcontext
import sys

getcontext().prec=45
base=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('results')
def load(name):
    with open(base/(name+'.csv')) as h:
        return list(DictReader(h))
def get(name,**kwargs):
    r=[r for r in load(name) if all(r[k]==str(v) for k,v in kwargs.items())]
    assert len(r)==1
    return r[0]
def near(x,y):
    assert abs(float(x)-float(y))<2e-9,(x,y)
def gm(vals,weights):
    return (sum(D(n)*x.ln() for n,x in zip(weights,vals))/sum(weights)).exp()

for e in load('envelopes'):
    p=int(e['extra_pixels'])
    L,Q,M,H,A,B,C,T=[D(e[k]) for k in ['S_min_floor','S_Q1_floor','S_med_floor',
        'S_Q3_floor','A_Q1_ceiling','A_med_ceiling','A_Q3_ceiling','A_max_ceiling']]
    s=gm([L,Q,M,H],[17,17,18,17])
    # Direct inequality E(log R) >= E[g(R)] with a quadratic g.
    mu=D('190.65')
    v=D('100.55')**2
    b=mu+v/(mu-L)
    beta=(L.ln()-b.ln()-(L-b)/b)/(L-b)**2
    assert beta<0 and b>D('190.75')
    bound=b.ln()+(mu-b)/b+beta*((mu-b)**2+v)
    for lab,w in [('box70',[17,18,17,18]),('box50',[12,13,12,13]),
                  ('any50of70',[0,15,17,18]),('roc50of70',[0,15,23,12]),
                  ('roc50box50',[12,13,13,12])]:
        a=gm([A,B,C,T],w)
        row=get('geometric',comparison=lab,extra_pixels=p)
        near(row['S_GM_floor'],s)
        near(row['A_GM_ceiling'],a)
        near(row['GMR_floor'],s/a)
        near(row['S_GM_from_mean_SD_min'],bound.exp())
        if lab.endswith('70'):
            max_a=D('27.25')*70/sum(w)
            near(row['GMR_plus_A_rounded_mean'],s/min(a,max_a))
            near(row['GMR_S_mean_SD_plus_A_mean'],bound.exp()/max_a)
    if p==3:
        assert Q>2*C and Q<2*T and L>2*A and L<2*B and H<2*T
    if p==4:
        assert Q<2*C

for lab,nc,omit,maxdrop,na,exception,area in [('box70',70,0,16,52,16,52*52+17*17),
     ('box50',50,0,11,37,11,52*37+17*12),('any50of70',70,20,6,32,6,52*32),
     ('roc50of70',70,20,12,38,12,52*38)]:
    m=get('median_conditions',comparison=lab,gate='roc' if lab.startswith('roc') else 'q3',extra_pixels=3)
    assert int(m['A_min_count'])==na and int(m['max_high_C_A'])==maxdrop
    assert 52-17==35 and na-exception==(nc-omit)//2+1
    v=get('area_floors',comparison=lab,max_multiplier=2,adverse_fraction=0,extra_pixels=3)
    assert int(v['strict_pairs_min'])==area
print('Decimal geometric means, quadratic certificate, counts and strict comparisons checked.')
