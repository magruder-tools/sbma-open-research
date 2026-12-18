"""P54h. Rational certificate independent of the nonlinear envelope code.
Coordinates are read in memory. Only totals and bounds leave this process.
"""
import base64,csv,hashlib,io,json,sys
from fractions import Fraction as Q
from pathlib import Path
from PIL import Image


def observations(f,cut):
    b=Path(f).read_bytes()
    assert hashlib.md5(b).hexdigest()=="9ea8994425be22561b6f8018742aae39"
    blob=base64.b64decode(json.loads(b)['cells'][44]['outputs'][0]['data']['image/png'])
    assert hashlib.sha256(blob).hexdigest()=="c308300a0c6ad92119ff0253e9353956038a18ed34a6aa76c9ddff373873240f"
    a=Image.open(io.BytesIO(blob))
    assert a.size==(975,975) and a.mode=="RGB"
    px=a.load()
    def purple(x,y):
        r,g,b=px[x,y]
        return b-r>=cut and b-g>=cut and abs(r-g)<14 and r<215
    # Match grid column centers from independent horizontal tick calibration.
    # Window half-width 4 pixels. Exclude the high non-grid cluster.
    out={}
    for j in range(-14,-1):
        mid=686339+32554*j
        xs=[x for x in range(200,640) if abs(1000*x-mid)<=4000]
        out[j]=[y for y in range(220 if j not in (-8,-7) else 335,790) if any(purple(x,y)for x in xs)]
    # A purple pixel between the -8 and -7 grid marks is over 11 pixels away
    # from every integer center and cannot be from any of those marks.
    off=[(x,y)for x in range(439,448)for y in range(255,285)if purple(x,y)]
    assert any(min(abs(1000*x-(686339+32554*j))for j in out)>11200 for x,y in off)
    # The off-grid mark must be within 20 rows of that pixel, away from
    # retained pixels in the two neighboring strips.
    return out


def select(data,D,reverse):
    # A greater-than-D row gap precludes a common center.
    X=[];Y=[]
    for j,rows in data.items():
        last=None
        for p in sorted(rows,reverse=reverse):
            if last is None or abs(last-p)>D:
                X.append(j)
                Y.append(-p)
                last=p
    assert len(X)<110
    return X,Y


def certify(X,Y,r,sign):
    n=len(X)
    C=[sign*y for y in Y]
    # Construct integer weights orthogonal to the intercept. Any vector
    # satisfying the checks would suffice. Binary search only finds one.
    def test(b):
        w=[1000000*x-b*y for x,y in zip(X,C)]
        total=sum(w)
        z=[n*v-total for v in w]
        dot=sum(c*k for c,k in zip(z,C))+r*sum(abs(k)for k in z)
        return z,dot
    lo,hi=-1,100000
    while lo+1<hi:
        mid=(lo+hi)//2
        if test(mid)[1]>0:lo=mid
        else:hi=mid
    z,dot=test(hi)
    zx=sum(x*t for x,t in zip(X,z))
    norm=sum(t*t for t in z)
    assert sum(z)==0 and zx>0 and dot<=0 and norm>0
    return Q(zx*zx,norm),hi


def upper_decimal(q):
    # Round a ceiling outwards at 1e-6.
    u=-(int((-q*10**6)//1))
    return f"{u//10**6}.{u%10**6:06d}"


def run(notebook,target):
    rows=[]
    for cut in [24,32,36]:
        data=observations(notebook,cut)
        for D in [14,16,18,20]:
            for rev in [False,True]:
                X,Y=select(data,D,rev)
                pos,bp=certify(X,Y,D//2,1)
                neg,bn=certify(X,Y,D//2,-1)
                sse=min(pos,neg)
                ssx=sum((x+8)**2 for x in X)+(110-len(X))*36
                ssx_mean=ssx-110*Q(155,100)**2
                row=dict(contrast=cut,diameter=D,reverse=rev,
                         mandatory=len(X),other=110-len(X),positive_weight=bp,negative_weight=bn,
                         positive_sse_floor=int(pos),negative_sse_floor=int(neg),
                         max_ssx=ssx,max_ssx_mean=float(ssx_mean),
                         r2_upper=upper_decimal(1-sse/ssx),
                         r2_upper_mean=upper_decimal(1-sse/ssx_mean))
                rows.append(row)
                if cut==32 and not rev:print(row)
    with (Path(target)/"certificate.csv").open('w')as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


if __name__=='__main__':run(*sys.argv[1:])
