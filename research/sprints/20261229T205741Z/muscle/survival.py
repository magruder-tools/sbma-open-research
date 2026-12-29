"""Illustrative survival sensitivity for cross-sectional arrays. Never link RNA and KM mice."""
from shared import *
from compare import scores
import fitz,sys

def read_plot(pdf,out):
    # Fig 5g. Fixed axes from inspection of native embedded raster, top-left origin.
    d=fitz.open(pdf)
    assert any(t[0]==121 for t in d[9].get_images())
    pix=fitz.Pixmap(d,121)
    assert (pix.height,pix.width,pix.n)==(1637,1772,3)
    image=np.frombuffer(pix.samples,np.uint8).reshape(1637,1772,3)[1145:,898:,:].astype(int)
    rows=[]
    for day in [168,180]:
        x=round(97+465*day/350)
        for a,k in [('N',-1),('H',1)]:
            t=k*(image[:435,x-2:x+3,0]-image[:435,x-2:x+3,2])
            y=np.where(t>70)[0]
            s=(432-y)/389
            rows.append(dict(day=day,arm=a,x=x,top=y.min(),bottom=y.max(),median=np.median(s),
                             min_with_axis=(431-y.max())/389,max_with_axis=(433-y.min())/389))
    write(out,'survival_read',rows)
    a,b=[r['median'] for r in rows[2:]]
    assert .43<a<.45 and .65<b<.68
    return a,b

def trim(v,p):
    # Column-vector-friendly exact empirical p fraction, with fractional endpoint mass.
    v=np.sort(v,axis=-1)
    if p<=0:return v[...,0],v[...,-1]
    n=v.shape[-1]
    w=np.clip(p*n-np.arange(n),0,1)
    return (v @ w)/w.sum(),(v @ w[::-1])/w.sum()

def limits(x,y,q,r,shift):
    a,b=trim(y,q)
    l,u=trim(x,r)
    return a-u-shift,b-l-shift
def omitted(x):
    return np.array([np.delete(x,i) for i in range(len(x))])

def limit_at(x,y,u,v,q,r):
    # x,y affected normal/high. u,v control normal/high.
    x1,y1,u1,v1=[omitted(z) for z in [x,y,u,v]]
    xl,xh=trim(x1,r)
    yl,yh=trim(y1,q)
    c=v1.mean(1)[:,None]-u1.mean(1)[None,:]
    low=yl[:,None]-xh[None,:]
    high=yh[:,None]-xl[None,:]
    for ref in ['affected','relative']:
        off=0 if ref=='affected' else v.mean()-u.mean()
        shift=0 if ref=='affected' else c
        a,b=limits(x,y,q,r,off)
        yield dict(ref=ref,normal_fraction=r,high_fraction=q,lo=a,hi=b,fold_lo=2.**a,fold_hi=2.**b,
                   omit_min=low.min()-np.max(shift),omit_max=high.max()-np.min(shift),
                   min_gap_high=trim(y,q)[0]-v.mean(),min_pair_high=y.min()-v.max())

def threshold(x,y,shift,t):
    # Largest fraction retained under monotonicity permitting a contrast <= t.
    f=lambda q:limits(x,y,q,1,shift)[0]-t
    if f(0)>0:return np.nan
    if f(1)<=0:return 1.
    l,h=0.,1.
    for _ in range(52):
        m=(l+h)/2
        if f(m)>0:h=m
        else:l=m
    return l

def run(folder,out):
    a,b=read_plot(source(folder,{'diet'})['PMC4911374.1.pdf'],out)
    sets=[('observed',1.,1.),('day180',a/b,1.),('day168_low',.52,1.),('day168_high',.58,1.),
          ('half',.5,1.),('one_fifth',.2,1.),('day180_frechet',(a+b-1)/b,(a+b-1)/a),('support',0.,0.)]
    rows=[];cut=[]
    for p,arm,score,strong,clean in scores(out):
        if p['series']!='GSE68441' or not p['measure'].startswith('Sln'):continue
        if p['scale'] not in ['matrix','raw_net','raw_offset','processed'] or score.isna().all():continue
        x,y,u,v=[score[arm==k].dropna().to_numpy() for k in ['KIN','KIH','WTN','WTH']]
        h=p|dict(n=x.size,h=y.size,c=u.size,d=v.size)
        for label,q,r in sets:
            for row in limit_at(x,y,u,v,q,r):
                rows.append(h|dict(scenario=label)|row)
        for name,offset in [('affected',0),('relative',v.mean()-u.mean())]:
            cut.append(h|dict(ref=name,q_to_zero=threshold(x,y,offset,0),
                         q_to_half=threshold(x,y,offset,-1),lo_any_high=y.min()-x.mean()-offset,
                         hi_any_high=y.max()-x.mean()-offset))
    write(out,'survival_bounds',rows)
    write(out,'survival_threshold',cut)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable checks')
    run(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else HERE/'results')
