#!/usr/bin/env python3
"""JASMITT public aggregate crosswalk. No individual records."""
from pathlib import Path
import csv

root=Path(__file__).resolve().parents[1]/'results'
root.mkdir(exist_ok=True)
def save(name,header,rows):
    with (root/(name+'.csv')).open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(header.split())
        for row in rows:
            w.writerow([round(float(v),7) if isinstance(v,float) else v for v in row])

# Entries are printed incidences (people, events) without sums over people.
# Columns 1/2 K105 PDF60 Table 2.7.6.1-24 (06DB).
# Columns 3/4 K106 PDF50 Table 2.7.6.2-23 (11DB treatment-naive).
# Columns 5/6 K108 PDF1 Table 2.7.6.3-26 (06DB/07OP both periods).
# Columns 7/8 K102 PDF36 Tables 2.7.4.2-19 and -20 (Category 2 active,
# Category 1 active). Category 2 placebo and Category 1 placebo below.
cols=['06_active','06_placebo','11_active','11_placebo','early_all','delayed_all','cat2_active','cat1_active']
N=[100,99,42,42,100,99,142,240]
fr={
'foot'       : [(2,2),(1,1),(0,0),(2,2),(8,8),(6,8),(2,2),(13,15)],
'vertebral_compression': [(0,0)]*4+[(2,3),(2,2),(0,0),(4,5)],
'ankle'      : [(0,0),(0,0),(1,1),(0,0),(1,1),(1,3),(1,1),(3,5)],
'humerus'    : [(0,0)]*4+[(2,2),(1,1),(0,0),(3,3)],
'tibia'      : [(0,0)]*4+[(1,1),(2,2),(0,0),(3,3)],
'fibula'     : [(0,0)]*4+[(0,0),(2,2),(0,0),(2,2)],
'hand'       : [(0,0)]*4+[(1,1),(1,1),(0,0),(2,2)],
'rib'        : [(0,0)]*4+[(1,1),(1,1),(0,0),(2,2)],
'femur'      : [(0,0)]*4+[(0,0),(1,1),(0,0),(1,1)],
'ischium'    : [(0,0)]*4+[(0,0),(1,1),(0,0),(1,1)],
'sacrum'     : [(0,0)]*4+[(1,1),(0,0),(0,0),(1,1)],
'wrist'      : [(0,0)]*4+[(1,1),(0,0),(0,0),(1,1)],
'avulsion'   : [(0,0),(0,0),(1,1),(0,0),(0,0),(0,0),(1,1),(1,1)],
'pelvis'     : [(0,0),(1,1),(0,0),(0,0),(0,0),(1,1),(0,0),(0,0)]
}
# All remaining category 1/2 placebo fracture terms were absent.
p2={'foot':(3,3),'pelvis':(1,1)}
p1={'foot':(2,2)}
def events(row):
    return [v for _,v in row]
def people(row):
    return [v for v,_ in row]
def total(rows):
    return [sum(c) for c in zip(*rows)]
f=total(events(r) for r in fr.values())
assert f==[2,2,2,2,19,23,4,42]
n=total(people(r) for r in fr.values())
source=[]
checks=[]
for k,r in fr.items():
    assert len(r)==8 and all(0<=p<=e for p,e in r)
    for c,den,(p,e) in zip(cols+['cat2_placebo','cat1_placebo'],N+[141,42],r+[p2.get(k,(0,0)),p1.get(k,(0,0))]):
        source.append([k,c,den,p,e])
    a,b,c,d,e,h,i,j=events(r)
    # Test both re-coded pools and the crossover for each fracture term.
    assert a+c==i and b+d==p2.get(k,(0,0))[1] and d==p1.get(k,(0,0))[1]
    assert e+h-b+c==j
    assert i==r[0][0]+r[2][0]==r[6][0]
    assert e>=a and h>=b
    checks.append([k,a,b,c,d,e,h,e-a,h-b,j-i,e+h-a-b])
save('fracture_terms','preferred_term group denominator people coded_events',source)
save('phase_checks','term early_06 delayed_06 active_11 placebo_11 early_144 delayed_144 extension_early extension_delayed extension_from_pools extension_from_arms',checks)
