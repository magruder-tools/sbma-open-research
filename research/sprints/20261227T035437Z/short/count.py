"""What dot counts can reproduce Fig. 1E and 1F? Only marginal summaries are compared.
The calculation uses a single vertical coordinate, so it is invariant to the origin and axis range.
"""
from pathlib import Path
from itertools import product
from statistics import mean,stdev
from math import sqrt
from urllib.request import urlopen
import sys,hashlib
import numpy as np
from PIL import Image
from figure import read,GRID,REGIONS
from reference import write,HERE

URL='https://pmc-oa-opendata.s3.amazonaws.com/PMC13669589.1/gr1.webp'
SHA='7efe3302d524816dc6a71d067a2b84e700a8dcfefdcd9c900034b78a25165785'


def forms(folder):
    yield 'pdf',read(folder)
    path=folder/'gr1.webp'
    if not path.exists():
        with urlopen(URL,timeout=120) as f:b=f.read(5000000)
        assert hashlib.sha256(b).hexdigest()==SHA
        path.write_bytes(b)
    assert hashlib.sha256(path.read_bytes()).hexdigest()==SHA
    c=np.array(Image.open(path).convert('RGB'),float)
    assert c.shape==(2007,1600,3)
    yield 'webp',c


def circles(a,x,y,top,sx,sy):
    # Coordinates expressed in units of the embedded PDF image.
    v,u=np.mgrid[-5:6,-5:6]
    r2=(u/sx)**2+(v/sy)**2
    inside=r2<=4.5
    ring=(r2>=8.)&(r2<=16.5)
    candidates=[]
    for j in range(int(top*sy),int(y*sy)+1):
        for i in range(round(x*sx)-11,round(x*sx)+12):
            crop=a[j-5:j+6,i-5:i+6]
            score=crop[inside].mean()-crop[ring].mean()
            if score>45:candidates.append((score,j,i))
    ans=[]
    for score,j,i in sorted(candidates,reverse=True):
        if all((j-y0)**2+(i-x0)**2>36 for y0,x0,_ in ans):ans.append((j,i,score))
    dots=sorted((y-yy/sy,score) for yy,xx,score in ans if score>115)
    return [h for h,s in dots],min(s for h,s in dots),max(s for _,_,s in ans if s<=115)


def sem(h):return stdev(h)/sqrt(len(h))


def fourth(t,m):
    # For a proposed mean m, the fourth observation must be 4*m-sum(t).
    # Centered sum of squares / (4*3) for its squared SEM.
    d=sum(t)-3*m
    return sqrt((sum((x-m)**2 for x in t)+d*d)/12)


def max_margin(t,m,s,p):
    # Three visible heights, inferred mean at the bar edge and cap at m+s.
    # For adjustable mean M and cap C the required SEM is C-M. Moving C
    # down to its lowest height maximizes SEM4-(C-M). This is convex in
    # the other four independent coordinates, hence maximized at a corner.
    # Even the implied missing value may be negative. Exclusion is one-sided.
    assert len(t)==3
    upper=-float('inf')
    for corner in product([-p,p],repeat=4):
        M=m+corner[0]
        x=[v+e for v,e in zip(t,corner[1:],strict=True)]
        upper=max(upper,fourth(x,M)-(m+s-p-M))
    return upper


def check(name,label,region,h,m,s,score,runner):
    n=len(h)
    ref=dict(encoding=name,panel=label[0],quantity=label[1],region=region,
             dots=n,minimum_score=score,next_score=runner,
             mean_bar_px=m,mean_dots_px=mean(h),sem_bar_px=s,sem_dots_px=sem(h),
             delta_mean_px=mean(h)-m,delta_sem_px=sem(h)-s,delta_cap_px=mean(h)+sem(h)-(m+s))
    # The extracted values themselves give a witness, allowing 2 px on the bar and cap.
    assert abs(ref['delta_mean_px'])<2 and abs(ref['delta_cap_px'])<2
    assert abs(ref['delta_sem_px'])<2 and n==(4 if label[0]=='E' else 3)
    trials=[]
    for mask in (range(4) if n==4 else [None]):
        t=[v for i,v in enumerate(h) if i!=mask]
        assert abs(fourth(t,m)-sem(t+[4*m-sum(t)]))<1e-8
        assert abs(fourth(t,m)**2-(sem(t)**2/2+(mean(t)-m)**2))<1e-8
        for px in [0,1,2,3,4,5]:
            upper=max_margin(t,m,s,px)
            if n==4 and px>=2:assert upper>=0
            trials.append(dict(encoding=name,panel=label[0],quantity=label[1],region=region,
                                mask_rank_from_low=mask+1 if mask is not None else '',
                                pixels=px,maximum_sem4_minus_required_px=upper,excluded=upper < -1e-8))
    return ref,trials


def run(cache,out):
    fits=[];test=[];color=[];leverage=[]
    for name,a in forms(cache):
        sx=a.shape[1]/1713;sy=a.shape[0]/2148
        for label,(y0,top,maxval,*bars) in GRID.items():
            for region,(x,y,cap) in zip(REGIONS,bars,strict=True):
                x0=round(x*sx)
                reg=a[int(top*sy):int(y0*sy)+1,x0-8:x0+9]
                colored=(reg.max(2)-reg.min(2)>42)&(reg.max(2)>45)
                first=(int(top*sy)+np.flatnonzero(colored.sum(1)>=3)[0])/sy
                assert abs(first-y)<=3
                color.append(dict(encoding=name,label=label,region=region,marked_edge=y,detected=first,delta=first-y,cap="",cap_detected="",cap_delta=""))
                if label[-1]=='B':continue
                cy=round(cap*sy)
                ds=a[cy-5:cy+6,x0-6:x0+7].mean(axis=(1,2))
                best=(cy+np.argmin(ds)-5)/sy
                assert ds.min()<145 and abs(best-cap)<1
                color[-1].update(cap=cap,cap_detected=best,cap_delta=best-cap)
                h,score,runner=circles(a,x,y0,top,sx,sy)
                fit,rows=check(name,label,region,h,y0-y,y-cap,score,runner)
                fits.append(fit);test.extend(rows)
                for p in [0,3,5]:
                    unit=maxval/(y0-top)
                    lo=[max(0,v-p)*unit for v in h]
                    hi=[(v+p)*unit for v in h]
                    assert h[-1]-h[-2]>2*p
                    leverage.append(dict(encoding=name,panel=label[0],quantity=label[1],region=region,
                          dots=len(h),pixels=p,mean=mean(h)*unit,
                          mean_after_removing_largest=mean(h[:-1])*unit,min_after=mean(lo[:-1]),
                          max_after=mean(hi[:-1]),min_guaranteed_above_one=sum(v>1 for v in lo),
                          max_possible_above_one=sum(v>1 for v in hi),share=h[-1]/sum(h),
                          share_lower=lo[-1]/(lo[-1]+sum(hi[:-1])),share_upper=hi[-1]/(hi[-1]+sum(lo[:-1]))))
    write(out,'influence',leverage)
    write(out,'count_fits',fits)
    write(out,'fourth',test)
    write(out,'color',color)
    for px in [2,3,4,5]:
        for grp in ['E','F']:
            vals=[r['maximum_sem4_minus_required_px'] for r in test if r['pixels']==px and r['panel']==grp]
            print(px,grp,'excluded',sum(x<0 for x in vals),'/',len(vals),'margin',min(vals),max(vals))


if __name__=='__main__':
    if not __debug__:raise ValueError('Keep assertions enabled')
    run(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else HERE/'results')
