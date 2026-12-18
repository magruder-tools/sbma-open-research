"""W14i-k. Extract the eight aggregate subscale rows only. All source pages remain external."""
import sys, re, csv
from pathlib import Path
import numpy as np
from math import sqrt
from itertools import product
from mental import W,F,B,U,NAMES,calc,dot
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'visits'))
from appendix import source, Cell
def save(name,rows):
    rows=list(rows)
    r=root/'results'
    r.mkdir(exist_ok=True)
    with (r/(name+'.csv')).open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
def ratings():
    doc=source()
    txt=' '.join((doc[20].get_text()+doc[21].get_text()).split())
    txt=txt.split('Norm-Based Quality of Life (SF-36v2)')[1].split('International Index of Erectile')[0]
    dom='Physical functioning|Role physical|Bodily pain|General health|Vitality|Social functioning|Role emotional|Mental health'
    assert re.findall(dom,txt)==dom.split('|')
    cell=r' (\d{1,2}\.\d) ± (\d{1,2}\.\d) \((\d{1,2}\.\d)-(\d{1,2}\.\d)\) (\d+)'
    rows=re.findall(r'(Baseline|12 Mo\.|24 Mo\.)'+cell*2,txt)
    assert len(rows)==24
    D={}
    for i,r in enumerate(rows):
        v=(0,12,24)[i%3]
        assert r[0]==('Baseline' if v==0 else f'{v} Mo.')
        k=i//3
        for arm,j in enumerate([1,6]):
            m,s,a,b,n=map(float,r[j:j+5])
            assert n==[(24,24 if k==3 else 25),(22 if k==0 else 23,20),(23,21)][i%3][arm]
            D[arm,v,k]=Cell(int(n),m,s,a,b)
    return D
# Table 4. Placebo first, then active. Order of outcomes is PCS, MCS.
base=(((35.2,9.9),(50.9,12.7)),((34.,12.8),(52.4,11.1)))
diff=((( -3.6,8.4),(3.3,9.3)),((2.1,6.1),(-3.2,10.2)))
# Registry entries #13-14, 12 months only. Treat as points, conditional on units.
diff12=(((-.9,6.5),(.6,11.1)),((2.5,5.9),(.1,7.9)))
def vectors(D):
    return {(i,t):np.array([D[i,t,k].m for k in range(8)]) for i in range(2) for t in (0,12,24)}
def means(D):
    V=vectors(D)
    for a,b in product([0,1],[0,12,24]):
        for j,w in enumerate(W):
            print(['placebo','active'][a],b,['PCS','MCS'][j],round(calc(w,V[a,b]),4))
    for t in (12,24):
        s=V[1,t]-V[0,t];ini=V[1,0]-V[0,0]
        print(t,'contrast in changes',np.round(s-ini,3))
        for k,q in zip(('standard','Farivar','NHMS oblique','NHMS orthogonal'),(W,F,B,U)):
            print(k,np.round(np.array(q) @ (s-ini),4),np.round(np.array(q)[:,:4] @ (s-ini)[:4],4),np.round(np.array(q)[:,4:] @ (s-ini)[4:],4))
if __name__=='__main__':means(ratings())
