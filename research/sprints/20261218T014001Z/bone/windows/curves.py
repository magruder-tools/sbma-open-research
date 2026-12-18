"""B10b. Vector geometry of published aggregate curves, no reconstruction of individual records."""
import hashlib,sys
from pathlib import Path
import numpy as np
import requests,pymupdf
from windows import save
URL='https://pmc-oa-opendata.s3.amazonaws.com/PMC12676183.1/PMC12676183.1.pdf'
DIGEST='e42c9841c113367c6a28dccc25273bef224dbfc3a55cefd25d32f523eb0230a7'
def paths():
    if len(sys.argv)>1:b=Path(sys.argv[1]).read_bytes()
    else:
        r=requests.get(URL,timeout=90);r.raise_for_status();b=r.content
    assert hashlib.sha256(b).hexdigest()==DIGEST
    d=pymupdf.open(stream=b,filetype='pdf')
    p=d[8]
    assert '0.044' in p.get_text()
    return p.get_drawings()
def transform(D,ix,iy,start,step,two=False):
    X=np.array([a[1].x for a in D[ix]['items']])
    Y=np.array([a[1].y for a in D[iy]['items']])
    xv=start+np.arange(len(X))*step
    yv=np.arange(6)/5
    sl=slice(None,None,len(X)-1) if two else slice(None)
    tx=np.poly1d(np.polyfit(X[sl],xv[sl],1))
    sl=slice(None,None,len(Y)-1) if two else slice(None)
    ty=np.poly1d(np.polyfit(Y[sl],yv[sl],1))
    assert max(abs(tx(X)-xv))<.2 and max(abs(ty(Y)-yv))<.002
    return tx,ty
def stairs(D,j,tx,ty):
    items=D[j]['items']
    assert all(a[0]=='l' and (a[1].x==a[2].x or a[1].y==a[2].y) for a in items)
    u=[(tx(a[1].x),ty(a[1].y),ty(a[2].y)) for a in items if a[1].y!=a[2].y]
    if j==20:u.insert(0,(tx(items[0][1].x),0.,ty(items[0][1].y)))
    assert all(c>b for a,b,c in u)
    return u
def main():
    D=paths();v=[];cross=[]
    for j,ix,iy,start,step,tag,targets in [
        (13,5,7,0,20,'age_SBMA',[20,40,51,60,70]),
        (9,5,7,0,20,'age_control',[20,40,51,60,70]),
        (20,16,18,-30,10,'from_weakness_SBMA',[-10,0,10,20,30])]:
        for alt in [False,True]:
            tx,ty=transform(D,ix,iy,start,step,alt)
            u=stairs(D,j,tx,ty)
            cal='endpoints' if alt else 'all_ticks'
            for k in targets:
                rng={}
                for h in [.25,.5]:
                    for sign in [-1,1]:
                        rng['value_'+str(sign*h)]=round(float(max([c for a,b,c in u if a<=k+sign*h]or[0])),6)
                v.append(dict(curve=tag,calibration=cal,year=k,**rng))
            for cut in [.25,.5]:
                z=[(a,b,c) for a,b,c in u if b<cut<=c]
                if not z:
                    assert j==9
                    continue
                assert len(z)==1
                a,b,c=z[0]
                cross.append(dict(curve=tag,calibration=cal,level=cut,year=round(float(a),4),
                               lower=round(float(b),6),upper=round(float(c),6)))
    save('landmarks',v);save('crossings',cross)
if __name__=='__main__':main()
