"""P54. Extract plot-level geometry from open figure sources without exporting rows."""
import base64,io,hashlib,json,sys
from pathlib import Path
from PIL import Image
import numpy as np
from scipy import stats,optimize
N=361
A=110


def read(notebook,article=False):
    if not article:
        buf=Path(notebook).read_bytes()
        assert hashlib.md5(buf).hexdigest()=="9ea8994425be22561b6f8018742aae39"
        p=json.loads(buf)['cells'][44]['outputs'][0]['data']['image/png']
        buf=base64.b64decode(p)
        sha='c308300a0c6ad92119ff0253e9353956038a18ed34a6aa76c9ddff373873240f'
    else:
        buf=Path(article).read_bytes()
        sha='184df8f2a834ea8b1e848bcc697895cb6bbc23f3ae2c9289ec0143da727741a0'
    assert hashlib.sha256(buf).hexdigest()==sha
    return np.asarray(Image.open(io.BytesIO(buf))).astype(int)


def calibration(a):
    r=a[:,:,0]
    def ticks(v,values):
        q=np.where(v>15)[0]
        t=np.split(q,np.where(np.diff(q)>1)[0]+1)
        c=np.array([np.average(z,weights=v[z]) for z in t])
        f=np.polyfit(values,c,1)
        assert np.max(abs(np.polyval(f,values)-c))<.55
        return f
    orig=len(a)>500
    dx,x0=ticks((255-r[866:873] if orig else 255-r[329:332,:350]).mean(axis=0),np.arange(-15,6,5))
    dy,y0=ticks((255-r[:,119:126] if orig else 255-r[:,36:39]).mean(axis=1),np.arange(100,-1,-20))
    return x0,dx,y0,-dy


def axis(a):
    x0,dx,y0,dy=calibration(a)
    Y,X=np.mgrid[:a.shape[0],:a.shape[1]]
    return (X-x0)/dx,(y0-Y)/dy


def line(a,thresh=65):
    x,y=axis(a)
    # Exclude panel edges, labels and top left statistics before selecting the black line.
    use=(x>-12.1)&(x<5.5)&(y<108)&(y>-3)&~((x<-6)&(y>85))
    keep=use&(np.ptp(a,axis=-1)<8)&(a[:,:,1]<thresh)
    f=stats.linregress(x[keep],y[keep])
    assert f.rvalue>.999
    return f.slope,f.intercept,(50-f.intercept)/f.slope,f.intercept-5*f.slope


def occupancy(a,cut,span,limit=48):
    x,y=axis(a)
    x0,dx,y0,dy=calibration(a)
    r,g,b=a.transpose(2,0,1)
    mask=(b-r>=cut)&(b-g>=cut)&(r<210)&(np.abs(r-g)<14)&(y<=limit)&(y>=0)
    k=0
    for i in range(2,15):
        yy=np.where(mask&(np.abs(x+i)<.15))[0]
        stop=-1
        for j in np.unique(yy):
            if j>stop:
                k+=1
                stop=j+span
    return k


def ribbon(a,threshold=13,limit=10,loss="soft_l1"):
    # Confidence band on notebook graph. Exclude columns contaminated by color.
    x0,dx,y0,dy=calibration(a)
    slope,intercept,*_=line(a)
    series=[]
    for i in range(320,906):
        x=(i-x0)/dx
        y=y0-(intercept+slope*x)*dy
        edges=[]
        for sign in [-1,1]:
            rows=round(y)+sign*np.arange(4,39)
            sample=a[rows,i]
            u=255-sample.mean(axis=1)
            q=np.where(u<threshold)[0]
            if not len(q) or q[0]<2:break
            j=q[0]
            if np.max(np.ptp(sample[:j+2],axis=1))>limit:break
            edges.append(rows[j-1]+sign*(u[j-1]-threshold)/(u[j-1]-u[j]))
        if len(edges)==2 and abs(np.mean(edges)-y)<1:
            series.append((x,(edges[1]-edges[0])/(2*dy)))
    x,h=np.array(series).T
    q=stats.t.ppf(.975,N-2)
    def error(p):
        xm,ss,s=p
        return dy*(q*s*np.sqrt(1/N+(x-xm)**2/ss)-h)
    w=optimize.least_squares(error,(-1,5000,17),bounds=([-5,100,1],[5,20000,50]),loss=loss,f_scale=.35)
    xm,ss,s=w.x
    total=ss*slope**2+(N-2)*s**2
    return dict(threshold=threshold,limit=limit,loss=loss,columns=len(x),xm=xm,ssx=ss,ym=intercept+slope*xm,
               residual_sd=s,marginal_r2=ss*slope**2/total,response_sd=np.sqrt(total/N),
               median_pixel_error=np.median(abs(w.fun)))


def inference(p,r2,rmse,beta=4.48):
    # For an ordinary t test of one linear coefficient and convention RMSE^2 = RSS/n.
    df=N-5
    t=stats.t.isf(p/2,df)
    partial=t**2/(df+t**2)
    extra=t**2/df*(1-r2)
    x_rms=rmse*t/(abs(beta)*np.sqrt(df))
    return dict(t=t,partial=partial,extra=extra,others=r2-extra,reverse_slope=partial/beta,
             reverse_error=x_rms*np.sqrt(1-partial),response_sd=rmse/np.sqrt(1-r2),time_rms=x_rms)


if __name__=='__main__':
    import pandas as pd
    n,j,out=sys.argv[1:]
    out=Path(out)
    z=read(n)
    p=read(n,j)
    rows=[]
    for panel,a,spans in [('notebook',z,[13,15,18,20]),('article',p,[6,7,8,9])]:
        print(panel,calibration(a))
        for k in [45,65,110,140]:print(k,np.round(line(a,k),4))
        for cut in [12,24,32]:
            for d in spans:
                rows.append(dict(source=panel,channel_difference=cut,span=d,
                          score_limit=48,minimum_marks=occupancy(a,cut,d)))
    r=pd.DataFrame(rows)
    print(r.groupby(['source','span']).minimum_marks.agg(['min','max']))
    r.to_csv(out/'occupancy.csv',index=False)
    a=pd.DataFrame([ribbon(z,t,c,l)for t in [11,12,13,14,15] for c in [6,10,16]for l in ['soft_l1','linear']])
    print(a[(a.limit==10)&(a.loss=='soft_l1')].round(4).to_string(index=False))
    a.to_csv(out/'band.csv',index=False,float_format='%.8g')
    for v in [(2.57e-49,.7389,14.3892),(1.40e-49,.74,14.39)]:
        print(v,{k:round(x,6)for k,x in inference(*v).items()})
