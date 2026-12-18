"""Which set of coordinates is compatible with the public NIH Fig 5A scatter?
Only numeric summaries are saved. Requires the archived PDF named PMC6697171.1.pdf.
"""
from pathlib import Path
from itertools import combinations
import hashlib,sys
import pymupdf
import numpy as np
import pandas as pd
from scipy import ndimage
from scipy.spatial import cKDTree
from string import ascii_uppercase as abc


def page(f):
    assert hashlib.sha256(f.read_bytes()).hexdigest()=='9a14d8101dee2e7f40395a0189a545e0d71b181b0e1ed91fbaf2e1d445d9696f'
    d=pymupdf.open(f)
    src=d[30]
    assert 'Figure 5.' in src.get_text() and len(src.get_images())==1
    img=pymupdf.Pixmap(d,src.get_images()[0][0])
    assert (img.width,img.height,img.n)==(1020,603,3)
    return np.frombuffer(img.samples,np.uint8).reshape(img.height,img.width,3).astype(float)


def centres(image,kind,cut):
    # Panel limits and Ubr4 text bounds are read manually from the embedded raster.
    # Grid lines correspond to half-unit steps for protein and whole units for RNA.
    rna=kind=='RNA'
    x0,x1=(301,525) if rna else (35,260)
    levels=image.mean(axis=2)
    ii,jj=np.indices(levels.shape)
    ok=(jj>=x0)&(jj<x1)&(ii>=15)&(ii<138)
    ok &= ~((ii>=112)&(ii<121)&(jj>=311)&(jj<332)) if rna else ~((ii>=129)&(ii<138)&(jj>=43)&(jj<63))
    m,n=ndimage.label(ok&(levels<cut),structure=np.ones((3,3)))
    out=[]
    for i,sl in enumerate(ndimage.find_objects(m),1):
        mask=m[sl]==i
        h,w=mask.shape
        if mask.sum()<3 or max(w,h)>6:continue
        weight=(cut-levels[sl])*mask
        red=image[sl][:,:,0]-image[sl][:,:,1]
        out.append([np.average(t[sl],weights=weight)for t in (jj,ii)]+[np.max(red[mask])])
    return np.array(out)


def score(points,kind,columns,xy,cut):
    x0,y0,sx,sy=(384.0,91.4,28.14,-15.06) if kind=='RNA' else (134.7,76.35,50.07,-40.18)
    coords=xy*[sx,sy]+[x0,y0]
    tree=cKDTree(coords)
    err,ix=tree.query(points[:,:2])
    top=np.argsort(-points[:,0])[:4]
    return dict(panel=kind,cutoff=cut,columns=columns,n=len(err),median=np.median(err),
                within1=sum(err<=1),within2=sum(err<=2),max=np.max(err),
                above5=sum(err>5),rightmost_median=np.median(err[top]),
                red_within1=sum((points[:,2]>100)&(err<=1)),red=sum(points[:,2]>100))


def calculate(pdf,rna,protein,out):
    pic=page(pdf)
    vals=rna.iloc[:,1:10].to_numpy(float)
    base=vals[:,:3].mean(axis=1)
    fc=rna.iloc[:,10].to_numpy(float)
    scores=[]
    tmt=np.log2(protein.iloc[:,5:15].to_numpy(float))
    normal=tmt[:,:4].mean(axis=1)
    geometric=np.c_[tmt[:,7:].mean(axis=1)-normal,tmt[:,4:7].mean(axis=1)-normal]
    for cut in [200,216,230]:
        dots=centres(pic,'RNA',cut)
        p=centres(pic,'protein',cut)
        scores.append(score(p,'protein','TMT arithmetic',protein.iloc[:,[17,15]].to_numpy(float),cut))
        scores.append(score(p,'protein','TMT geometric',geometric,cut))
        for c in combinations(range(3,9),3):
            x=np.log2(vals[:,c].mean(axis=1)/base)
            cols=''.join(abc[v+1] for v in c)
            scores.append(score(dots,'RNA',cols,np.column_stack([x,fc]),cut))
        if cut==216:
            z=dots[np.argsort(-dots[:,0])[:4],:2]
            print('Largest four estimated RNA coordinates',np.round((z-[384.,91.4])/[28.14,-15.06],3))
    s=pd.DataFrame(scores)
    s.to_csv(out/'image_check.csv',index=False,float_format='%.6g')
    print(s[s['columns'].isin(['TMT arithmetic','TMT geometric','GHI','HIJ'])].round(3).to_string(index=False))
    print('Best two by number within one pixel, RNA')
    print(s[s.panel=='RNA'].sort_values(['cutoff','within1'],ascending=[True,False]).groupby('cutoff').head(2).to_string(index=False))


def bars(pdf,workbook,out):
    # Page 33. The green group was chosen after inspecting the figure.
    d=pymupdf.open(pdf)
    m=pymupdf.Pixmap(d,d[32].get_images()[0][0])
    assert (m.width,m.height,m.n)==(1003,1020,3)
    red,green,blue=np.frombuffer(m.samples,np.uint8).reshape(1020,1003,3).astype(float).transpose(2,0,1)
    z=(green>200)&(green-red>65)&(green-blue>15)
    centers=[608,646,684,722,799,837,876,914,952]
    b=pd.read_excel(workbook,sheet_name='6F').dropna().set_index('Unnamed: 0')
    assert b.index.tolist()=='Ubr4 Hat1 Rbbp4 Rbbp7 Cd101 Sln Sqstm1 Mt2 Aldh3a1'.split()
    a=b.to_numpy().reshape(9,4,4)
    delta=np.log2(a[:,:,2:]/a[:,:,:2])
    offset=delta-delta[:,0,0][:,None,None]
    print('Maximum absolute offset from cross-gene mean',np.max(abs(offset-offset.mean(axis=0))))
    def read(w):
        y=np.array([390+np.flatnonzero(z[390:628,j-4:j+5].sum(axis=1)>=w)[0]for j in centers])
        return (628-y)/85
    top=read(1)
    rows=[]
    for threshold in [3,4,5]:
        bar=read(threshold)
        for n in [2,3,4]:
            for ix in combinations(range(4),n):
                v=a[:,1,:][:,ix]
                y=v.mean(axis=1)
                upper=y+v.std(axis=1,ddof=1)/np.sqrt(n)
                err=abs(bar-y)
                hi=abs(upper-top)
                rows.append([threshold,''.join(abc[j+5]for j in ix),n,err.mean(),max(err),hi.mean(),max(hi)])
    pd.DataFrame(rows,columns='width columns n mean_bar_error max_bar_error mean_tip_error max_tip_error'.split()).to_csv(
        out/'bar_check.csv',index=False,float_format='%.9g')


if __name__=='__main__':
    folder,out=map(Path,sys.argv[1:])
    path=folder/'NIHMS1536139-supplement-3.xlsx'
    calculate(folder/'PMC6697171.1.pdf',pd.read_excel(path,sheet_name=1),pd.read_excel(path,sheet_name=0),out)
