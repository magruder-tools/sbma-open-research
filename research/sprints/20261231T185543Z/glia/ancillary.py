"""Ancillary assays in the source workbook. Group-level descriptive checks only.
No linkage assumed across sheets, no pseudoreplication of microscopy observations.
"""
import sys
from fractions import Fraction
from itertools import combinations
import numpy as np
from calcium import exact
from nuclei import source_sheets,save

def vector(data):
    r=np.array(data,dtype=float)
    assert np.isfinite(r).all() and r.ndim==1
    return r

def comparison(panel,system,age,assay,target,x,y,ratio=True):
    x,y=vector(x),vector(y)
    assert len(x)>=2 and len(y)>=2
    assert not ratio or (min(x)>0 and min(y)>0)
    a,b=x.mean(),y.mean()
    dx=(x.sum()-x)/(len(x)-1)
    dy=(y.sum()-y)/(len(y)-1)
    return dict(panel=panel,system=system,age=age,assay=assay,target=target,
        nc=len(x),na=len(y),control=a,expanded=b,difference=b-a,
        ratio=b/a if ratio else None,higher_pairs=(y[:,None]>x).sum(),pairs=len(x)*len(y),
        lower_difference=dy.min()-dx.max(),upper_difference=dy.max()-dx.min(),
        lower_ratio=dy.min()/dx.max() if ratio else None,upper_ratio=dy.max()/dx.min() if ratio else None,
        arrangement_P=exact(y,x))

def bounds(x):
    # An animal with n_i observations assigns each weight 1/(3 n_i).
    # Rearrangement gives both sharp extrema conditional on all possible partitions.
    z=np.sort(vector(x))
    n=len(z)
    assert n>=3 and z.min()>0
    for i in range(1,n//3+1):
        for j in range(i,(n-i)//2+1):
            k=n-i-j
            assert 1<=i<=j<=k
            w=np.repeat(1/np.array([i,j,k],float),[i,j,k])/3
            assert abs(w.sum()-1)<1e-12
            yield (Fraction(k,i),w @ z,w @ z[::-1],f'{i}+{j}+{k}')

def microscopy(sheet,panel,age,target,c):
    x,y=[vector([row[q] for row in sheet[3:] if row[q] is not None]) for q in [c,c+1]]
    assert all(len(set(r))>5 for r in [x,y])
    t,u=list(bounds(x)),list(bounds(y))
    cutoffs=sorted(set(r[0] for r in t+u))
    def extrema(rows,cutoff):
        keep=[v for v in rows if v[0]<=cutoff]
        if not keep:return None
        return min(keep,key=lambda v:v[1]),max(keep,key=lambda v:v[2])
    def record(rule,cap):
        a,b=extrema(t,cap),extrema(u,cap)
        if a is None or b is None:return
        return dict(panel=panel,week=age,gene=target,rule=rule,max_imbalance=float(cap),
            control_n=len(x),expanded_n=len(y),pooled_ratio=y.mean()/x.mean(),median_ratio=np.median(y)/np.median(x),
            low_ratio=b[0][1]/a[1][2],high_ratio=b[1][2]/a[0][1],
            low_control_counts=a[1][3],low_expanded_counts=b[0][3],
            high_control_counts=a[0][3],high_expanded_counts=b[1][3])
    tight=next(v for v in cutoffs if v>=max(min(g[0] for g in rows) for rows in (t,u)))
    for label,cap in [('near_equal',tight),('1.5x',1.5),('2x',2),('3x',3),('4x',4),('any',max(cutoffs))]:
        yield record(label,cap)
    for cap in cutoffs:
        r=record('first_straddle',cap)
        if r and r['low_ratio']<=1<=r['high_ratio']:
            yield r
            break

def cross(folder,out):
    book=source_sheets(folder)
    obs=[]
    def series(name,index,col,labs,system,age,assay,panel,n=3,n2=None,step=3):
        t=list(book[name].values)
        for j,lab in enumerate(labs):
            x=[r[col+step*j] for r in t[index:index+n]]
            y=[r[col+step*j+1] for r in t[index:index+(n2 or n)]]
            obs.append(comparison(panel,system,age,assay,lab,x,y))
    for i,k in enumerate(['Asic2','Fam155a','Cntnap2','Grip1']):
        series('Fig.7H',3+6*i,0,[k],'Oli-neu','culture','PCR','7H')
    for wk,start,tab,stain,markers,letters in [(6,0,'F,G','S.Fig.16H,K','S.Fig.16B-E','S16B-E'),
                                              (13,6,'I,J','S.Fig.6C,F','Fig.2C','2D-G')]:
        genes=['Asic2','Fam155a']
        series('S.Fig.18A-D',2,start,genes,'cord',wk,'PCR','S18A-B' if wk==6 else 'S18C-D')
        series('S.Fig.18'+tab,2,0,genes,'cord',wk,'blot','S18'+tab)
        series(markers,4,0,['Pdgfra','Sox10','Mog','Apc'],'cord',wk,'blot',letters)
        series(stain,2 if wk==6 else 4,0,['Sox10','Apc'],'cord',wk,'positive cells',
               'S16H,K' if wk==6 else 'S6C,F',4 if wk==6 else 3)
    series('S.Fig.17B,C',3,0,['Sox10','Apc'],'cord vs 24Q',6,'blot','S17B,C')
    series('S.Fig.17E,F',3,0,['Sox10','Apc'],'cord vs 24Q',15,'blot','S17E,F',2,3)
    series('S.Fig.22B,C',3,0,['ASIC2','FAM155A'],'human cord','autopsy','blot','S22B,C',step=4)
    series('Fig.2J',4,0,['SOX10'],'human cord','autopsy','blot','2J')
    series('S.Fig.32E-H',3,0,['Olig2','NeuN','Fam155a','Cntnap2'],'rat coculture','culture','blot','S32E-H',step=4)
    for label,key in [('9L','active objects'),('9M','mean correlation')]:
        v=list(book['Fig. '+label].values)[1]
        obs.append(comparison(label,'rat coculture','culture','imaging',key,v[2:5],v[5:8],label=='9L'))
    t=list(book['S.Fig.32A-C'].values)
    for i,name in enumerate(['burst duration','intensity','burst strength']):
        r=[line[1+3*i] for line in t[2:8]]
        obs.append(comparison('S32A-C','rat coculture','culture','imaging',name,r[:3],r[3:6]))
    save(out,'orthogonal_assays',obs)
    checks=[]
    for page,lab in [(20,'Asic2'),(21,'Fam155a')]:
        k=f'S.Fig.{page}C,D'
        tab=list(book[k].values)
        for c,age in [(0,6),(3,13)]:
            assert tab[2][c].startswith(str(age)+'w') and '97Q' in tab[2][c+1]
            checks.extend(microscopy(tab,'S'+str(page)+('C' if c==0 else 'D'),age,lab,c))
    save(out,'microscopy_bounds',checks)
    book.close()

if __name__=='__main__':
    assert __debug__ and len(sys.argv)==3
    cross(*sys.argv[1:])
