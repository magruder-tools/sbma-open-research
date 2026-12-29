"""Cross-disease measurement checks, Wang Fig. 1 and Shang Fig. 2."""
from common import *
from io import BytesIO
import rank_bounds
from itertools import product
from scipy.ndimage import label,find_objects,distance_transform_edt,maximum_filter
from scipy.stats import spearmanr,pearsonr
from scipy.spatial.distance import cdist
import numpy as np
from PIL import Image
def scan(im,k,cut,gap=9):
    a=im<cut
    a[:150]=a[(663,761)[k]:]=a[:,:95]=a[:,875:]=False
    z=distance_transform_edt(a)
    p=(z>=8+k)&(maximum_filter(z,gap)==z)
    pts=np.array([((v[1].start+v[1].stop-1)/2,(v[0].start+v[0].stop-1)/2) for v in find_objects(label(p,np.ones((3,3)))[0])])
    while True:
        keep=np.triu(cdist(pts,pts)<4,1)
        if not keep.any():break
        a,b=np.argwhere(keep)[0]
        pts[a]=.5*(pts[a]+pts[b])
        pts=np.delete(pts,b,axis=0)
    return pts
def cal(k,pts):
    x,y=pts.T
    X=np.array([[70,241,412.5,584,755,927],[69,240,411,582,753,924.5]])[k]
    Y=np.array([[123,222.5,321.5,420.5,520,619,716.5]+[None]*3,[133,204.5,278,350,422.5,496,567.5,641,712.5,785]],object)[k][:(7,10)[k]].astype(float)
    return np.polyval(np.polyfit(X,np.arange(6)*5,1),x),np.polyval(np.polyfit(Y,(20,40)[k]-np.arange(len(Y))*5,1),y)
def wang(doc,out):
    notes=[];bars=[]
    for k,m in enumerate(['ADM','Trap']):
        num=[22,24][k]
        assert any(z[0]==num for z in doc[3].get_images())
        im=np.array(Image.open(BytesIO(doc.extract_image(num)['image'])).convert('L'))
        assert im.shape==((726,838)[k],945)
        for cut in (78,95,115,140,160):
            pts=scan(im,k,cut)
            x,y=cal(k,pts)
            positive=y>0
            for tag,z in [('signed',np.ones(len(x),bool)),('losses_only',positive)]:
                a,b=x[z],y[z]
                rs=lambda v:spearmanr(a,v).statistic
                rp=lambda v:pearsonr(a,v).statistic
                slope,intercept=np.polyfit(a,b,1)
                notes.append(dict(muscle=m,cut=cut,subset=tag,n=len(a),drops=sum(b>0),
                    gt5=sum(b>5),ge10=sum(b>=10),rho_pct=rs(b),rho_mv=rs(a*b),
                    pearson_pct=rp(b),pearson_mv=rp(a*b),pct_slope=slope,pct_intercept=intercept))
            for eps in [0.5,1.5,3]:
                xl,yl=cal(k,pts+[-eps,eps])
                xh,yh=cal(k,pts+[eps,-eps])
                uv=np.stack([t*u for t in (xl,xh) for u in (yl,yh)])
                for tag,v,l,h in [('percent',y,yl,yh),('voltage',x*y,uv.min(0),uv.max(0))]:
                    bound=rank_bounds.band(x,v,xl,xh,l,h)
                    for N in ([52,54] if k==0 else [38]):
                        f=rank_bounds.augment(bound,len(x),N)
                        bars.append(dict(muscle=m,cut=cut,n=len(x),jitter_px=eps,variable=tag,
                            full_n=N,visible_min=bound[0],visible_max=bound[1],extended_min=f[0],extended_max=f[1]))
    save(out,'als_scatter',notes)
    save(out,'als_missing',bars)

def shang(doc,out):
    # Table 1 bins, Table 2 group summaries, Fig. 2 signed-change equations.
    assert any(z[0]==129 for z in doc[3].get_images())
    assert '7.53' in doc[2].get_text() and '3.39' in doc[2].get_text()
    specs=[('Trap',[7.53,3.59,9.10,3.25,.5210,-13.05],[.005]*4+[.00005,.005],[16,15,31,27,61]),
           ('ADM',[7.99,3.74,9.94,3.39,.2241,-2.830],[.005]*4+[.00005,.0005],[1,0,2,15,132])]
    rows=[]
    def estimates(a,b,c,d,m,h):
        # Conditional on OLS and same measurements, with sample SD.
        ex=(62*a+88*c)/150
        ex2=(61*b*b+62*a*a+87*d*d+88*c*c)/150
        return np.array([ex,ex2,-(m*ex+h),-(m*ex2+h*ex)/100,
                         -m*(ex2-ex*ex)/100])
    for muscle,value,width,bins in specs:
        assert sum(bins)==150
        # All corner values enclose these summaries here by monotonicity:
        # for E[XY] the derivative 2*m*x+h must keep its sign over each group range.
        # It is negative in Trap and positive in ADM. The two mean intervals are disjoint.
        assert value[0]+.005<value[2]-.005
        for x in (value[0],value[2]):
            limits=[2*(value[4]+d*width[4])*(x+d*.005)+value[5]+d*width[5] for d in [-1,1]]
            assert limits[0]*limits[1]>0
        v=np.array([estimates(*(value+np.array(z)*width)) for z in product([-1,1],repeat=6)])
        for label,q,a,b in zip(['E_X_mV','E_X2_mV2','E_loss_pct','E_loss_mV','covariance_correction_mV'],
                              estimates(*value),v.min(0),v.max(0)):
            rows.append(dict(muscle=muscle,summary=label,estimate=q,rounding_min=a,rounding_max=b,
                            n_ge10=sum(bins[:3]),n_ge20=bins[0]))
    save(out,'als_moments',rows)
if __name__=='__main__':
    root,out=inputs()
    rank_bounds.verify()
    wang(article(root,5430284),out)
    shang(article(root,7059024),out)
