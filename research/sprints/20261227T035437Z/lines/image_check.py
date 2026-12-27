"""What is colored in Fig. 5i? Quantify two encodings of one image.
No source imagery or row-level expression data are emitted.
"""
from pathlib import Path
import io,sys
import fitz
import pandas as pd
import numpy as np
from PIL import Image
from scipy.stats import spearmanr
from source import get,reported,publish


def images(cache):
    with fitz.open(get(cache,'pdf')) as doc:
        fig,=[j for j in doc[7].get_image_info(xrefs=True) if (j['width'],j['height'])==(1541,2291)]
        data=doc.extract_image(fig['xref'])['image']
        yield 'PDF',Image.open(io.BytesIO(data)),1694,2206,1691,2209
    yield 'web',Image.open(get(cache,'image')),805.5,1049,804,1051


def signals(cache):
    for tag,im,u,v,l,r in images(cache):
        a=np.array(im.convert('RGB'),float)
        h,w,c=a.shape
        assert (w,h)==dict(PDF=(1541,2291),web=(733,1090))[tag]
        if tag=='PDF':
            # Midpoint of 0 label, half-separation of +5 and -5 ticks, inner color strip
            zero,span,x0,x1=1949,142.75,103,114
        else:zero,span,x0,x1=927,68,49,55
        bar=np.arange(int(u)+4,int(v)-4)
        colors=np.median(a[bar,x0:x1],axis=1)
        values=5*(zero-bar)/span
        for edges in ['middle','inset','outer','interior']:
            top,bottom=(l,r) if edges=='outer' else (u,v)
            y=np.floor(top+(np.arange(72)+.5)*(bottom-top)/72).astype(int)
            if edges=='inset':
                y[0]+=1
                y[-1]-=1
            m=np.stack([np.median(a[y,int(w*p):int(w*q)],axis=1)
                        for p,q in ((.12,.22),(.29,.395))],axis=1)
            x=255-m
            red_blue=m[:,:,0]-m[:,:,2]
            signed=np.sign(red_blue)*np.sqrt(np.sum(x*x,axis=2))
            d2=np.sum((m[:,:,None,:]-colors[None,None,:,:])**2,axis=3)
            est=values[np.argmin(d2,axis=-1)]
            keep=(m.max(2)>45).all(1)
            if edges=='interior':keep[:1]=keep[-1:]=False
            for score,sign in [('signed',signed),('red_blue',red_blue),('bar',est)]:
                yield tag,edges,score,sign,keep


def agreement(a,b):
    return int((np.sign(a)==np.sign(b)).sum())


def rho(a,b):return spearmanr(a,b).statistic


def run(cache,out):
    main,sel=reported(cache)
    rows=[]
    for tag,edges,score,sig,keep in signals(cache):
        d,t=sel[['d','t']].to_numpy()[keep].T
        left,right=sig[keep].T
        row=dict(image=tag,edges=edges,score=score,rows=len(d),
                 rho_left_D=rho(left,d),rho_right_T=rho(right,t),
                 rho_right_DplusT=rho(right,d+t),sign_left_D=agreement(left,d),
                 sign_right_T=agreement(right,t),sign_right_DplusT=agreement(right,d+t),
                 equal_color_directions=agreement(left,right))
        if score=='bar':
            for label,s,q in [('D',left,d),('T',right,t),('DplusT',right,d+t)]:
                err=np.abs(s-q)
                row['median_err_'+label]=np.median(err)
                row['p90_err_'+label]=np.quantile(err,.9)
        rows.append(row)
    df=pd.DataFrame(rows)
    print(df[(df.edges=='middle')|((df.edges=='inset')&(df.score=='bar'))].to_string(index=False))
    publish(df,out,'colors')


if __name__=='__main__':
    if not __debug__:raise ValueError('Keep assertions enabled')
    run(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).with_name('results'))
