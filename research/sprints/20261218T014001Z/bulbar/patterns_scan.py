#!/usr/bin/env python3
"""W13 | Optional Figure 1 bar calibration. Python 3.10+, NumPy and PyMuPDF.
Read the public PDF in memory or give a saved local copy as argument.
Only derived aggregate results are printed.
"""
from hashlib import sha256
from itertools import permutations
from sys import argv
from urllib.request import urlopen
import numpy as np
import pymupdf
from patterns import N,V,Q,fisher,chi,subgroup

URL='https://pmc-oa-opendata.s3.amazonaws.com/PMC5553229.1/PMC5553229.1.pdf'
HASH='a4ceb53118a06d8b314723f670e711ec1e3d23a7201b8063eed0f752eab86b9a'
# Abbreviated descriptions of the 14 features in the comparison panel.
LABELS=['vallecular','pyriform','piecemeal','epiglottic','tongue residue',
        'nasal','tongue movement','closure','pharyngeal','coating','rolling',
        'backward','airway tip','forward']
A_INDEX=[0,2,3,4,5,6,8,9,10,12,13,14,15,16]

def read():
    if len(argv)>1:
        with open(argv[1],'rb') as f:
            data=f.read()
    else:
        data=urlopen(URL,timeout=45).read()
    if sha256(data).hexdigest()!=HASH:
        raise ValueError('Source version changed. Recheck page before use.')
    doc=pymupdf.open(stream=data,filetype='pdf')
    page=doc[4]
    ref=page.get_images()[0][0]
    px=pymupdf.Pixmap(doc,ref)
    assert (px.height,px.width,px.n)==(1394,949,3)
    return np.frombuffer(px.samples,dtype=np.uint8).reshape(px.height,px.width,px.n)

def widths(img,upper):
    x0,y0,step=(382,50.5,20.7) if upper else (388,983,26.05)
    vals=[]
    for j in A_INDEX if upper else range(14):
        y=int(y0+j*step)
        row=img[y,x0+2:855]
        solid=np.where((row[:,0]<120)&(row[:,2]>130))[0][-1]+2
        openbar=max(np.where(img[y+5,x0+3:855].max(axis=1)<176)[0],default=-3)+3
        vals.append((int(solid),int(openbar)))
    return vals

def candidates(length,n,tol):
    # 100 percent spans about 448 pixels. Combined tolerance covers
    # calibration and endpoint reading. Vary the tolerance in main.
    return [i for i in range(n+1) if abs(length-448*i/n)<=tol]

def main():
    img=read()
    a,b=widths(img,True),widths(img,False)
    raw=[(a[j][1],b[j][1],b[j][0]) for j in range(len(b))]
    counts=[[round(x*n/448) for x,n in zip(row,N)] for row in raw]
    assert counts[0]==V and counts[2]==Q
    for j in [0,2]:
        print(LABELS[j],'open A, open B, solid B pixels',raw[j],'derived',counts[j])
        print('  possible with ±3 pixels',
              [candidates(x,n,3) for x,n in zip(raw[j],N)])
        print('  solid A pixels, implied by solid+open B',a[j][0],
              round(sum(counts[j][1:])*448/111,3))
    worst=max(abs(x-448*c/n) for row,z in zip(raw,counts)
              for x,n,c in zip(row,N,z))
    all_delta=max(abs(blue-448*sum(z[1:])/111) for (blue,_),z in zip(a,counts))
    print('maximum pixel mismatch, 42 input widths and 14 upper totals',
          round(worst,4),round(all_delta,4))
    print('unique readings within ±3 pixels',
          sum(len(candidates(x,n,3))==1 for row in raw for x,n in zip(row,N)))
    assert worst<=3 and all_delta<=3
    # Compare to each P printed in Figure 1 for these features.
    # -1 denotes <.001, None denotes nonsignificant.
    check=[[ -1,.025,.025,.035,.041,-1,-1,.007,-1,.003,.003,.001,.005,.019],
           [None,.047,-1,-1,.033,.004,.001,None,.045,None,.004,None,None,None]]
    for i,z in enumerate(counts):
        a0=chi(111,sum(z[1:]),53,z[0])
        b0=chi(53,z[2],58,z[1])
        for h,p_value in enumerate((a0,b0)):
            target=check[h][i]
            assert (p_value>=.05 if target is None else
                    p_value<.001 if target==-1 else
                    abs(p_value-target)<.0005)
    print('28/28 printed Pearson p comparisons compatible')
    print('full item vs healthy Fisher, sorted smallest three')
    ps=sorted((fisher(58,z[1],53,z[0]),name) for z,name in zip(counts,LABELS))
    print([(round(p,7),name) for p,name in ps[:3]])
    # Count each oriented feature pair with full-item lower proportion
    # above both other groups' upper proportions for "first without second".
    found=[]
    for i,j in permutations(range(14),2):
        x,y=counts[i],counts[j]
        lo=max(0,x[1]-y[1])
        hi=[min(x[k],53-y[k]) for k in (0,2)]
        if lo*53>58*max(hi):
            found.append((LABELS[i],LABELS[j],lo,*hi))
    print('182 pairs. Full minimum, healthy and lower maxima')
    for row in found:
        print(*row)

    # Every ordered pair among the selected signs. Test the direction
    # of the second in the first-positive subgroup, lower vs full item.
    found=[]
    for i,j in permutations(range(14),2):
        x,y=counts[i],counts[j]
        z=subgroup(53,x[2],y[2],58,x[1],y[1])
        if z[4]>0 or z[5]<0:
            found.append((LABELS[i],LABELS[j],round(z[4],5),
                          round(z[5],5),round(z[8],7)))
    print('Fixed signs among 182 conditional comparisons, RD limits and largest p')
    for row in found:
        print(*row)

if __name__=='__main__':
    main()
