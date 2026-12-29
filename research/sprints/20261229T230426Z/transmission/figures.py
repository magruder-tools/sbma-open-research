"""Aggregate remeasurement of two raster figures in a version-pinned PDF. No patient linkage."""
from common import *
from PIL import Image
from io import BytesIO
from scipy.ndimage import label,find_objects
MUSCLES=['APB','ADM','Trap','Del','Face']
N=dict(zip(MUSCLES,[35,32,37,35,32]))
# Figure 2 center and error figures copied visually in mV. The meaning of ± needs confirmation.
AMPS=dict(zip(MUSCLES,[(10.7,3.6),(8.9,3.4),(10.1,3.6),(11.6,5.4),(1.1,.7)]))
def load(doc,num,dims):
    a,=[im for im in doc[3].get_images() if im[0]==num]
    im=np.array(Image.open(BytesIO(doc.extract_image(a[0])['image'])).convert('L'))
    assert im.shape==dims
    return im
def blocks(v,k=0):
    return [(sl[0].start+k,sl[0].stop-1+k) for sl in find_objects(label(v)[0])]
def frequencies(doc):
    im=load(doc,44,(1172,1670))
    lines=blocks((im[250:1040,180:1170]<248).sum(1)>800,250)
    assert len(lines)==5
    cal=np.polyfit(np.mean(lines,axis=1),[80,60,40,20,0],1)
    freq={}
    for name,x in zip(MUSCLES,[310,500,690,879,1069]):
        windows=blocks((im[252:1004,x-11:x+12]<178).sum(1)>10,252)
        assert len(windows)==2 and all(11<=b-a<=18 for a,b in windows)
        freq[name]=[]
        for k,(l,h) in enumerate(windows):
            y=(l+h)/2
            pct=np.polyval(cal,y)
            count=round(pct*N[name]/100)
            # A 4-pixel displacement on the plot cannot change the integer.
            assert all(round(np.polyval(cal,y+j)*N[name]/100)==count for j in (-4,4))
            freq[name].append((y,pct,count))
    assert [freq[m][0][-1] for m in MUSCLES]==[13,8,26,30,14]
    assert [freq[m][1][-1] for m in MUSCLES]==[5,2,21,22,9]
    return freq

def dots(doc,cut=82):
    im=load(doc,48,(1055,1772))
    ticks=blocks((im[278:980,343:360]<200).sum(1)>=12,278)
    assert len(ticks)==6
    cal=np.polyfit(np.mean(ticks,axis=1),[50,40,30,20,10,0],1)
    vals={};desc=[];bar={}
    for name,cx in zip(['ADM','APB','Del','Face','Trap'],[481,736,1001,1252,1510]):
        # A horizontal stack is approximately 16.5 px wide for one mark and 14 px
        # wider for each additional mark. Ignore isolated speckles. Rejoin rows
        # cut through by the white overlays only within a single marker height.
        cropped=im[330:990,cx-92:cx+93]<cut
        spans=[]
        for l,h in blocks(cropped.any(1)):
            if h-l<3:continue
            if spans and spans[-1][1]-spans[-1][0]<10 and h-spans[-1][0]<=17:
                spans[-1]=(spans[-1][0],h)
            else:spans.append((l,h))
        v=[]
        for l,h in spans:
            xs=np.flatnonzero(cropped[l:h+1,:].any(0))
            extent=int(np.ptp(xs))+1
            num=1+round((extent-16.5)/14)
            assert abs(extent-16.5-14*(num-1))<4
            y=330+(l+h)/2
            val=np.polyval(cal,y)
            v.extend([val]*num)
            desc.append(dict(muscle=name,cut=cut,y=y,extent=extent,marks=num,plot_pct=val))
        vals[name]=np.sort(v)
        # Median-free detection of the horizontal midpoint of the diamond,
        # from the outer wings that do not cross the dark dots.
        stripes=np.c_[im[500:950,cx-109:cx-78],im[500:950,cx+78:cx+109]]
        dark=(255-stripes).mean(axis=1)
        row=int(np.argmax(dark))
        assert dark[row]>90
        ix=np.arange(row-1,row+2)
        bar[name]=np.polyval(cal,500+np.average(ix,weights=dark[ix]))
    return vals,desc,bar

def envelope(z,counts,delta,thresholds=True):
    lo=z-delta;hi=z+delta
    if thresholds:
        m=len(z);k=m-counts[0][2];j=m-counts[1][2]
        # Permit equality at the open end when calculating infima.
        hi[:k]=np.minimum(hi[:k],5)
        lo[k:]=np.maximum(lo[k:],5)
        hi[k:j]=np.minimum(hi[k:j],10)
        lo[j:]=np.maximum(lo[j:],10)
    assert (lo<=hi).all() and (np.diff(lo)>=-1e-7).all() and (np.diff(hi)>=-1e-7).all()
    return lo,hi

def extract(doc,out):
    f=frequencies(doc)
    summary=[];rows=[]
    for cut in [55,82,105]:
        vs,d,b=dots(doc,cut)
        rows+=d
        for m in MUSCLES:
            z=vs[m]
            n=N[m]
            assert len(z)==n-int(m=='Face')
            (y1,p1,c1),(y2,p2,c2)=f[m]
            for threshold in (5,10):
                expected=c1 if threshold==5 else c2
                # Maximum change needed at this cutoff, conditional on one symbol
                # per observation. The facial group lacks full coverage.
                displacement=np.nan
                if len(z)==n:
                    displacement=max(0,z[n-expected-1]-threshold,threshold-z[n-expected])
                    assert displacement<.65
                summary.append(dict(muscle=m,threshold=threshold,cut=cut,n=n,fig2_y=y1 if threshold==5 else y2,
                    fig2_pct=p1 if threshold==5 else p2,fig2_count=expected,marks=len(z),
                    marks_strict=int(sum(z>threshold)),min_shift_pp=displacement,
                    mark_mean=z.mean(),mark_sd=z.std(ddof=1),diamond_mid=b[m],
                    mean_minus_mid=z.mean()-b[m],amp_mean=AMPS[m][0],amp_error=AMPS[m][1]))
    save(out,'figure_rows',rows);save(out,'figure_checks',summary)

if __name__=='__main__':
    root,out=inputs()
    extract(article(root,13325735),out)
