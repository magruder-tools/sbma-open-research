"""P61d. Read bar positions from the original Figure 8 embedded JPEG.
No individual values are inferred. Heights serve only as a location check.
"""
from reported import *
from PIL import Image
# base y, y at full tick, full tick percent, first center x, step x,
# first printed value, bar-group interval in labeled units, number of positions.
# x measured from column 792, the left margin of the graph region.
GRID={
 'B':(346,124,50,130.6,18.73,.005,.001,19),
 'C':(344,124,50,636.2,23.8,.006,.002,15),
 'D':(739,507,25,132.4,9.72,400,200,35),
 'E':(742,509,60,637.0,29.55,500,500,12),
 'G':(1165,918,40,137.7,19.64,.004,.002,19),
 'H':(1165,919,40,639.0,21.96,.006,.002,17),
 'I':(1557,1334,30,143.55,17.37,400,200,20),
 'J':(1561,1336,25,630.1,14.22,400,200,24),
 'L':(1991,1770,25,133.75,10.57,.006,.002,33),
 'M':(1988,1773,20,645.4,15.27,.006,.002,22),
 'N':(2390,2146,25,128.9,13.23,200,200,28),
 'O':(2386,2155,20,651.1,19.88,400,200,18)}


def original(folder):
    f=pymupdf.open(folder/'motor1.pdf')
    data=f.extract_image(359)
    assert (data['width'],data['height'])==(1812,2482)
    assert sha256(data['image']).hexdigest().startswith('69cc09d0d2fa2376')
    return np.asarray(Image.open(io.BytesIO(data['image'])),dtype=float)[:,792:,:]


def estimate(im,panel,arm,threshold=25,edge=0):
    bottom,top,pct,x,spacing,first,step,n=GRID[panel]
    sign=1 if arm==1 else -1
    coord=np.arange(n)*spacing+x+sign*.19*spacing
    a=im[top:bottom+1]
    c=0 if arm==1 else 2
    ok=(a[:,:,c]-a[:,:,[1,2-c]].max(axis=2))>threshold
    bars=[]
    for mid in coord:
        r=np.arange(a.shape[1])
        # Require sustained color from the x axis upwards. Legend and text are above.
        region=abs(r-mid)<=max(.14*spacing,1.25)
        col=ok[:,region].any(axis=1)
        colored=np.flatnonzero(col)
        if not len(colored) or colored[-1]<bottom-top-3:
            bars.append(0.)
            continue
        gaps=np.where(np.diff(colored)>2)[0]
        first_pixel=colored[gaps[-1]+1] if len(gaps) else colored[0]
        bars.append(max(0,bottom-top-first_pixel+edge))
    p=np.array(bars)*pct/(bottom-top)
    y=p/sum(p)
    levels=first+step*np.arange(n)
    avg=y @ levels
    med=levels[np.argmax(y.cumsum()>=.5)]
    sd=np.sqrt(y @ (levels-avg)**2)
    # A separate interval uses all bins intersecting a deliberately wide .45-.55 band.
    lo=levels[np.argmax(y.cumsum()>=.45)]-step
    hi=levels[np.argmax(y.cumsum()>=.55)]+step
    return np.array([sum(p),avg,med,sd,lo,hi]),p


def audit(folder):
    files(folder)
    t=tables(folder)
    im=original(folder)
    result=[]
    for j,panel in enumerate(GRID):
        muscle=MUSCLES[j//4];model=MODELS[j%2]
        key='NADH' if j%4<2 else 'CSA'
        d=t.loc[(t.muscle==muscle)&(t.measure==key)&(t.model==model)].iloc[0]
        for arm in [0,1]:
            active=str(arm)
            v,p=estimate(im,panel,arm)
            a=np.array([estimate(im,panel,arm,c,h)[0]for c,h in product([15,25,40],[-1,0,1])])
            reported=float(d['median'+active])
            avg=float(d['mean'+active])
            width=GRID[panel][6]
            lo=a[:,4].min();hi=a[:,5].max()
            result.append([panel,active,v[0],a[:,0].min(),a[:,0].max(),v[1],v[2],v[3],lo,hi,
                         (avg-v[1])/width,reported<lo or reported>hi])
    return pd.DataFrame(result,columns='panel arm sum minsum maxsum avg med sd lo hi shift outside'.split())


if __name__=='__main__':
    result=audit(Path(sys.argv[1]))
    print(result.round(6).to_string(index=False))
    if len(sys.argv)>2:result.to_csv(Path(sys.argv[2])/'locations.csv',index=False,float_format='%.9g')
