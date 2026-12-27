"""Digitization audit for Fig. 1E,F. Cross-check bar heights and unlabeled sets.
No image is redistributed. Camera coordinates in pixels, origin at top left.
Run with checked PDF (or download to scratch).
"""
from pathlib import Path
from itertools import permutations,product
import sys,io,hashlib,urllib.request
import fitz
import numpy as np
from PIL import Image
from reference import write,HERE

URL='https://pmc-oa-opendata.s3.amazonaws.com/PMC13669589.1/PMC13669589.1.pdf'
SHA='db9019a56e58e2b8f948c59c33a642f9b58e6fdcf6c3047e64094e8f9d73c948'
# Baseline, top tick, axis maximum, (bar center x, upper bar edge, top SEM cap) for SC and brainstem.
# Top strokes read from axes and contiguous colored regions. Low B values in F are barely resolved.
GRID={
 'ER':(1579,1348.5,8,(733,1514,1487),(769,1515,1479)),
 'FR':(1579.5,1351.5,20,(1602,1493,1450.5),(1638,1449,1401)),
 'EA':(2037,1807.5,4,(733,1936.5,1910),(769,1985,1966.5)),
 'FA':(2036,1819.5,4,(1574,1975.5,1948),(1608,1945.5,1894)),
 'EB':(2038,1809,2.5,(339,1928,1893),(375,1961,1936.5)),
 'FB':(2035.5,1819.5,8,(1198,2029,2025.5),(1232,2032,2029))}
REGIONS=['spinal_cord','brainstem']


def read(folder):
    folder.mkdir(exist_ok=True,parents=True)
    path=folder/'pap.pdf'
    if not path.exists():
        with urllib.request.urlopen(URL,timeout=120) as f:b=f.read(25000000)
        assert hashlib.sha256(b).hexdigest()==SHA
        path.write_bytes(b)
    assert hashlib.sha256(path.read_bytes()).hexdigest()==SHA
    with fitz.open(path) as doc:
        target,=doc[5].get_image_info(xrefs=True)
        b=doc.extract_image(target['xref'])['image']
        image=np.array(Image.open(io.BytesIO(b)).convert('RGB'),float)
        assert image.shape==(2148,1713,3)
        return image


def centers(a,x,y,top):
    # Highest contrast between a white core and an approximately 3.5 px dark rim.
    # Four open circles per group were also confirmed visually in panel E.
    v,u=np.mgrid[-5:6,-5:6]
    r2=u*u+v*v
    inside=r2<=4
    ring=(r2>=9)&(r2<=16)
    candidates=[]
    for j in range(int(top),int(y)+1):
        for i in range(x-11,x+12):
            crop=a[j-5:j+6,i-5:i+6]
            score=crop[inside].mean()-crop[ring].mean()
            if score>100:candidates.append((score,j,i))
    ans=[]
    for score,j,i in sorted(candidates,reverse=True):
        if all((j-y0)**2+(i-x0)**2>36 for y0,x0 in ans):ans.append((j,i))
        if len(ans)==4:break
    assert len(ans)==4
    return np.sort([yy for yy,xx in ans])


def bounds(v,w):return (max(0,v-w),v+w)


def product_check(stats,modes):
    # If R=A/B individually and all units align, the sample moments obey
    # |mean(A)-mean(R)mean(B)| <= (n-1) SEM(R) SEM(B). Quantification n in F uncertain.
    out=[]
    for p,t in product(['E','F'],REGIONS):
        b,a,r=[stats[p+k,t] for k in 'BAR']
        for n,delta in product([4] if p=='E' else [4,3],modes):
            def span(row,key):return bounds(row[key],row['unit_per_pixel']*delta)
            A,B,R=[span(row,'mean') for row in [a,b,r]]
            SB,SR=[span(row,'sem') for row in [b,r]]
            d0=A[0]-B[1]*R[1]
            d1=A[1]-B[0]*R[0]
            c=(n-1)*SB[1]*SR[1]
            d=a['mean']-b['mean']*r['mean']
            u=(n-1)*b['sem']*r['sem']
            out.append(dict(panel=p,tissue=t,assumed_n=n,pixels=delta,AminusBR=d,
                covariance_min=d0,covariance_max=d1,maximum_bound=c,
                bound_not_excluded=(d0<=c and d1>=-c),
                implied_corr=d/u if u else None,
                corr_at_most_if_negative=d1/c if d1<0 and c else None))
    return out


def interval(mean,step,px):
    return np.maximum(0,mean-px*step),mean+px*step


def compare(stats,modes):
    out=[]
    for tissue in REGIONS:
        for delta in modes:
            rec=dict(tissue=tissue,pixels=delta)
            for label in 'ABR':
                e,f=[stats[p+label,tissue] for p in 'EF']
                lo,hi=[bounds(x['mean'],x['unit_per_pixel']*delta) for x in (e,f)]
                assert lo[0]>0
                rec[label+'_fold']=f['mean']/e['mean']
                rec[label+'_low']=hi[0]/lo[1]
                rec[label+'_high']=hi[1]/lo[0]
            out.append(rec)
    return out


def dots(tissue,points,stats,px,klo=1.,khi=1.):
    # For each anonymous triple, ask whether A=k*B*R can hold after rounding.
    # k is a positive common scale. The same k must work for all four triples.
    a,b,r=[points['E'+key,tissue] for key in 'ABR']
    (amin,amax),(bmin,bmax),(rmin,rmax)=[interval(u,stats['E'+key,tissue]['unit_per_pixel'],px)
                  for u,key in zip([a,b,r],'ABR')]
    assert rmin[-1]>rmax[-2] and bmin[1]>bmax[0]
    matches=0
    kmin=1e9;kmax=-1e9
    smallest=0
    for av,bv in product(permutations(range(4)),repeat=2):
        left=klo;right=khi
        for j in range(4):
            lower=bmin[bv[j]]*rmin[j]
            upper=bmax[bv[j]]*rmax[j]
            left=max(left,amin[av[j]]/upper)
            if lower>0:right=min(right,amax[av[j]]/lower)
        if left<=right:
            matches+=1
            smallest+=int(bv[3]==0)
            kmin=min(kmin,left);kmax=max(kmax,right)
    return dict(tissue=tissue,pixels=px,scale_low=klo,scale_high=khi,
                compatible=matches,largest_R_with_smallest_B=smallest,
                feasible_scale_min=kmin if matches else '',feasible_scale_max=kmax if matches else '',
                largest_R_share=max(r)/sum(r),
                largest_R_share_low=rmin[3]/(rmin[3]+sum(rmax[:3])),
                largest_R_share_high=rmax[3]/(rmax[3]+sum(rmin[:3])),
                mean_R_drop_largest=r[:3].mean(),low_drop_largest=rmin[:3].mean(),
                high_drop_largest=rmax[:3].mean())


def run(cache,out):
    a=read(cache)
    stats={}
    points={}
    controls=[]
    for label,(y0,top,maxval,*bars) in GRID.items():
        unit=maxval/(y0-top)
        for tissue,(x,y,cap) in zip(REGIONS,bars,strict=True):
            # Confirm the hand-read edge is close to the first visible run of color.
            region=a[int(top):int(y0)+1,x-8:x+9,:]
            colored=(region.max(2)-region.min(2)>42)&(region.max(2)>45)
            first=np.flatnonzero(colored.sum(1)>=3)[0]+int(top)
            assert abs(first-y)<=3
            rec=dict(panel=label[0],quantity=label[1],tissue=tissue,unit_per_pixel=unit,
                  mean=(y0-y)*unit,sem=(y-cap)*unit,pixel_center=x,y_edge=y,edge_from_color=first,y_upper_cap=cap)
            stats[label,tissue]=rec
            if label.startswith('E'):
                v=np.sort((y0-centers(a,x,y0,top))*unit)
                points[label,tissue]=v
                mean=v.mean();sem=v.std(ddof=1)/2
                assert max(abs(rec['mean']-mean),abs(rec['sem']-sem))<2*unit
                controls.append(dict(tissue=tissue,quantity=label[1],dot_mean=mean,dot_sem=sem,
                                 discrepancy_mean_px=(mean-rec['mean'])/unit,discrepancy_sem_px=(sem-rec['sem'])/unit))
    modes=[0,1,2,3,5]
    write(out,'figure_means',list(stats.values()))
    write(out,'checks',controls)
    write(out,'folds',compare(stats,modes))
    write(out,'moment_bound',product_check(stats,modes))
    rows=[dots(t,points,stats,p,l,h) for t in REGIONS for p in [1,2,3,5] for l,h in [(1,1),(.9,1.1),(.5,2)]]
    write(out,'dot_compatibility',rows)
    for q in rows:
        if q['scale_low']==1 and q['pixels']==3:print(q)


if __name__=='__main__':
    if not __debug__:raise ValueError('Keep assertions enabled')
    run(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else HERE/'results')
