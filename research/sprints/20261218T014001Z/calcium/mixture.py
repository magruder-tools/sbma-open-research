"""P61o–q. Test composition-only models with aggregate folds and uncertain overlap.
Numbers apply to a fixed-profile thought experiment only, not calibrated assay ratios.
"""
from ordering import *
from PIL import Image
from scipy.optimize import linprog
FIBER={
  "faja.jpg": [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC3865254.1/pone.0084304.g005.jpg",
    "14955e5f24eea235f62d5bcb2c6289b783f85b9897dc61fc395dff7d6d53f2e9"
  ]
}


def retrieve(folder,fetch):
    for name,(url,digest) in FIBER.items():
        p=folder/name
        if fetch and not p.exists():
            with urllib.request.urlopen(url,timeout=90)as h:data=h.read()
            assert hashlib.sha256(data).hexdigest()==digest
            p.write_bytes(data)
        assert hashlib.sha256(p.read_bytes()).hexdigest()==digest


def fibers(file):
    im=np.asarray(Image.open(file).convert('L'))
    assert im.shape==(634,683)
    # Panel A SERCA1a, panel B SLN. Estimate bar heights from the axes in each panel.
    # Stay off midpoint error-bar stems. The open bar determines the baseline.
    def thresholds(x0,x1,y0,y1,gray):
        q=im[y0:y1,x0:x1]<gray
        return np.flatnonzero(q.mean(axis=1)>.70)+y0
    for gray in [85,110,140,170,195]:
        a=[]
        for left,right,y in [(175,247,215),(520,601,220)]:
            top=thresholds(left,left+29,181,201,gray)
            base=thresholds(left,left+29,y-3,y+4,gray)
            solid=thresholds(right,right+55,85,119,gray)
            assert len(top)>=1 and len(base)>=1 and len(solid)>5
            x=base.mean()-top.mean()
            u=base.mean()-(solid.min()-.5)
            a.append([x,u])
        yield gray,np.array(a)


def reference(folder,out):
    rows=[]
    for g,v in fibers(folder/'faja.jpg'):
        for r in [0.,1.,2.]:
            # Independent height uncertainty in pixels, beyond the threshold choice.
            f=(v[:,1]-r)/(v[:,0]+r)
            h=(v[:,1]+r)/(v[:,0]-r)
            q=max(h[0]/f[1],h[1]/f[0])
            rows.append([g,r,*v.ravel(),*f,*h,q])
    t=pd.DataFrame(rows,columns='gray error pump_I pump_IIA sln_I sln_IIA pump_lo sln_lo pump_hi sln_hi maximum_ratio_spread'.split())
    t.to_csv(out/'reference.csv',index=False,float_format='%.9g')
    print(t[t.error==0].round(4).to_string(index=False))
    return t.maximum_ratio_spread.max()


def bounds(a,b):
    # p=initial share of the falling compartment, q=final share.
    # For a<1<b need q <= ap and 1-q >= b(1-p). Lower bound on p-q.
    assert 0<=a<1<b
    p=(b-1)/(b-a)
    q=a*p
    lp=linprog([1,-1],A_ub=[[-a,1],[-b,1]],b_ub=[0,1-b],bounds=(0,1))
    assert lp.success and abs(lp.fun-(p-q))<1.e-10
    return p,q,p-q


def sweep(folder,out):
    inputs(folder)
    out.mkdir(parents=True,exist_ok=True)
    mx=reference(folder,out)
    print('Envelope of reference ratio-of-ratios',mx)
    signs=[]
    for source,data in [('sheet',workbook(folder)),('graph',graphical(folder))]:
        # Marker-specific groups differ. This is a common-mixture calibration scenario.
        fold={k:y.mean()/x.mean() for k,x,y,*_ in data}
        b=fold['sln']
        for key in ('serca1','casq','ryr1','pv'):
            for d in [1,1.25,1.5,2,3]:
                # Allow both reported fold changes to move toward 1 by a factor d.
                a=fold[key]*d
                if a>=1 or b/d<=1:continue
                signs.append([source,key,d,a,b/d,*bounds(a,b/d)])
    h=pd.DataFrame(signs,columns='source low factor a b starting_fraction ending_fraction difference'.split())
    print(h.query('source=="sheet"').round(4).to_string(index=False))
    h.to_csv(out/'mixture.csv',index=False,float_format='%.9g')
    # Sharp range for the ratio of group mean ratios on an unknown common subset.
    # Both markers use the specified n controls and m cases. No cross-marker pairing.
    shared=[]
    for tag,(s,a) in [('sheet',analytes(folder)),('graph',graph_sets(folder))]:
        print(tag,'all available rows',s[1].mean()/s[0].mean()/(a[1].mean()/a[0].mean()))
        for n,m in itertools.product(range(1,5),range(1,len(s[1])+1)):
            def ex(v,n):
                b=np.sort(v)
                return np.array([b[:n].mean(),b[-n:].mean()])
            num=ex(s[1],m)*ex(a[0],n)
            den=ex(s[0],n)*ex(a[1],m)
            low,hi=num/den[::-1]
            def means(v,n):return np.array(list(combinations(v,n))).mean(axis=1)
            q=np.ravel(np.outer(means(s[1],m),means(a[0],n)))
            t=np.ravel(np.outer(means(s[0],n),means(a[1],m)))
            z=q[:,None]/t
            assert np.allclose([z.min(),z.max()],[low,hi])
            shared.append([tag,n,m,low,hi,low/mx])
    z=pd.DataFrame(shared,columns='source controls cases lower upper min_residual_multiplier'.split())
    print(z[z.controls.isin([1,4])&z.cases.ge(3)].round(4).to_string(index=False))
    z.to_csv(out/'shared.csv',index=False,float_format='%.10g')


def graph_sets(folder):
    d={k:(x,y)for k,x,y,*_ in graphical(folder)}
    return d['sln'],d['serca1']


if __name__=='__main__':
    path,dst=map(Path,sys.argv[1:3])
    retrieve(path,'--fetch' in sys.argv)
    sweep(path,dst)
