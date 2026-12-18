"""P63f. Descriptive stress test using one published field per group.
Never interpret segmented objects or fields as independent animals.
"""
from compare import *
from scipy.ndimage import binary_opening,binary_closing,generate_binary_structure
from scipy.spatial import ConvexHull
import pandas as pd
from itertools import product

START=[1120,1422,1716]
SCALE=[(1299,1376,358),(1600,1677,356),(1894,1972,357)]
def dim(y,x):
    points=np.column_stack([x,y])
    # Calipers on convex hull of unit pixel squares. Evaluate every
    # hull-edge normal and both axes. Minkowski addition of a unit
    # square increases projection width by |nx|+|ny|.
    v=points[ConvexHull(points).vertices]
    u=np.diff(v,axis=0,append=v[:1])
    a=np.vstack([np.eye(2),np.c_[-u[:,1],u[:,0]]]).astype(float)
    a=a/np.linalg.norm(a,axis=1,keepdims=True)
    minferet=(np.ptp(v @ a.T,axis=0)+abs(a).sum(axis=1)).min()
    w,Q=np.linalg.eigh(np.cov(points.T,bias=True)+np.eye(2)/12)
    aspect=np.sqrt(w[1]/w[0])
    angle=np.arctan2(Q[1,1],Q[0,1])%np.pi
    return minferet,aspect,angle


def measure(g,cut=105,con=1,height=342,opening=0,scale='fixed',lo=300,hi=2200):
    output=[]
    for arm,(x0,(s0,s1,sy)) in enumerate(zip(START,SCALE)):
        assert (g[sy,s0:s1+1]>200).all()
        px=100/(s1-s0+1 if scale=='field' else 78)
        sub=g[116:height,x0+2:x0+265]<cut
        if opening>0:sub=binary_opening(sub,iterations=opening)
        if opening<0:sub=binary_closing(sub,iterations=-opening)
        comp,_=label(sub,generate_binary_structure(2,con))
        areas=[];mins=[];elong=[];theta=[]
        for k,(yy,xx) in enumerate(find_objects(comp),1):
            if min(yy.start,xx.start,sub.shape[0]-yy.stop,sub.shape[1]-xx.stop)<=abs(opening):continue
            y,x=np.where(comp[yy,xx]==k)
            if not lo<=len(y)<=hi:continue
            m,a,f=dim(y,x)
            areas.append(len(x)*px**2);mins.append(m*px);elong.append(a);theta.append(f)
        if len(areas)<2:
            output.append([arm,len(areas)]+[np.nan]*10)
            continue
        q=np.exp(2j*np.asarray(theta)).mean()
        output.append([arm,len(areas),np.mean(areas),np.median(areas),np.mean(mins),np.median(mins),
            np.mean(elong),np.median(elong),abs(q),np.degrees(np.angle(q))*.5%180,
            np.mean(np.asarray(areas)>1800),np.mean(np.asarray(areas)>2400)])
    return pd.DataFrame(output,columns='arm count area median_area caliper median_caliper elong median_elong align angle prop1800 prop2400'.split())


def run(im):
    g=np.array(im.convert('L'),float)
    print('Default field summaries (descriptive only)')
    print(measure(g).round(3).to_string(index=False))
    print('Alternative with separation of narrow bridges at intensity 40')
    print(measure(g,cut=40,opening=3).round(3).to_string(index=False))
    vals=[]
    for cut,con,ht,op,scale,(lo,hi) in product([20,30,40,55,70,105,135,165,190],[1,2],[317,342],[-1,0,1,3],
                ['field','fixed'],[(250,3000),(300,2200),(500,1900)]):
        b=measure(g,cut,con,ht,op,scale,lo,hi)
        for t in (1,2):
            d=[t,cut,con,ht,op,scale,lo,hi]
            for name in ['area','caliper','median_area','median_caliper','elong','align','prop1800','prop2400']:
                d.append(b.loc[t,name]-b.loc[0,name])
            vals.append(d+[b['count'].min(),b['count'].max()])
    keys='arm cut con ht op scale lo hi area caliper median_area median_caliper elong align prop1800 prop2400 nlo nhi'
    df=pd.DataFrame(vals,columns=keys.split())
    print('Available',df[df.arm==1].groupby(['cut','op']).nlo.agg(lambda u:sum(u>=8)).unstack().to_string())
    for tag,u in [('All',df),('no morphology',df[df.op==0]),('no morphology, four-connected, common scale',df[(df.op==0)&(df.con==1)&(df.scale=='fixed')])]:
        print(tag)
        for arm,a in u.groupby('arm'):
            sel=a[a.nlo>=8].iloc[:,8:]
            print(arm,len(sel))
            if not len(sel):continue
            print(pd.DataFrame(dict(minimum=sel.min(),median=sel.median(),maximum=sel.max(),
                    positive=(sel>0).sum())).round(3).to_string())


if __name__=='__main__':run(load(Path(sys.argv[1]),'--fetch' in sys.argv))
