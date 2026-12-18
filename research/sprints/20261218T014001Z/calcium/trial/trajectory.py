"""P63a,e. Digitization sensitivity for Gromova et al., Fig. 5A and C.
All readings in pixels are descriptive. Do not use as individual data.
"""
from compare import load,Path,sys,np
from math import comb
from scipy.optimize import linprog

# Rows vehicle, CDN1163, reldesemtiv. Top left at (0,0).
# Centers of plotted markers at weeks 17 through 25.
GRIP=np.array([[208,225.5,263.7,284,297,285.7,278.5,308,309.5],
               [221.5,222.5,179,277,265.5,240,231.8,228.5,261],
               [210,225,250.3,291,254.5,286.5,308.5,317.5,342]])
TOL=np.full_like(GRIP,2.)
# Occluded or heavily overlapping centers for these series.
TOL[0,[1,3,5]]=4
TOL[2,[0,1,3,5,7]]=4
# Selected upper and lower error-cap locations. Order week, arm, y.
CAPS={19:[[241.5,285.8],[154,204]],24:[[297,319],[207,249]],25:[[284.5,334.8],[219.7,303.1]]}
# Heights measured from y=1021.4. The smallest bars sit very close
# to the horizontal baseline. Recheck with expanded reading error.
TOP=np.array([[1017.5,1009.5,975.5,904.5,818,771.5,836.9,904.4,965.6,988.1],
              [1017.7,1014.5,1001.5,947.5,863.5,790.7,810.2,865,930.7,950.2],
              [1017,1016.5,999.5,928.8,848.7,797.3,805,874.8,939.8,962.1]])
CTOP=np.array([[1016,1008,964,887,804,754,820,892,957,982],
               [1015,1013,996,933,844,781,796,844,920,940],
               [1017,1016,994,901,818,779,781,854,920,943]])
BINS=np.arange(10)
ARM=['Vehicle','CDN1163','Reldesemtiv']


def grip():
    y=.6+(418-GRIP)/621
    print('Group mean estimates, week 17 through 25')
    print(y.round(4))
    print('All arms below 1 even allowing marker-position error',np.all(y+TOL/621<1))
    for i,name in enumerate(ARM[1:],1):
        gap=y[i]-y[0];ep=(TOL[i]+TOL[0])/621
        print(name,'relative to vehicle',gap.round(4))
        for time in [np.arange(9),np.arange(4),np.arange(5,9)]:
            val=gap[time].mean();sens=ep[time].mean()
            print('mean weeks',time[0]+17,'to',time[-1]+17,
                  np.round([val,val-sens,val+sens],4))
        print('Any one week omitted',np.round([(gap.sum()-gap.max())/8,(gap.sum()-gap.min())/8],4))
        print('Baseline ratio that equalizes absolute group means (fixed baseline per arm only)',
              round(y[0].mean()/y[i].mean(),4),round(y[0,-1]/y[i,-1],4))
    for week,caps in CAPS.items():
        j=week-17
        c=np.array(caps)
        assert np.max(np.abs(c.mean(axis=1)-GRIP[:2,j]))<1
        sem=np.diff(c).ravel()/1242
        se=np.linalg.norm(sem)
        print(week,'CDN1163 gap, pointwise SE scenario, gap/SE',
              np.round([y[1,j]-y[0,j],se,(y[1,j]-y[0,j])/se],4))
    print('Allocation floor for a fixed two-arm comparison with k exchangeable cages per arm')
    for k in range(1,7):print(k,comb(2*k,k),2/comb(2*k,k))


def interval(v,weights,ep):
    # Bin probabilities, closed to 1. Each original bar height
    # gets independent error allowance. Constrain totals exactly.
    c=np.asarray(weights,float)
    bounds=list(zip(np.maximum(0,v-ep),np.minimum(1,v+ep)))
    z=[]
    for s in [1,-1]:
        f=linprog(s*c,A_eq=np.ones((1,len(c))),b_eq=[1],bounds=bounds,method='highs')
        assert f.success
        z.append(s*f.fun)
    return np.array(z)


def size():
    # Use displayed 0 and 30 percent ticks. Percent to fraction.
    v=(1021.4-TOP)/1023
    x=v/v.sum(axis=1,keepdims=True)
    print('Bin totals before closure (%)',np.round(v.sum(axis=1)*100,3))
    print('Means on 0 to 9 scale',np.round(x @ BINS,4))
    # SEM propagation upper bound conditional on the *read* cap distances.
    # Uses sum(v_i)=1 per animal. Subtract any constant from all weights.
    e=(TOP-CTOP)/1023
    assert e.min()>=0
    maxse=np.array([min(abs(BINS-t) @ q for t in BINS) for q in e])
    print('Conditional upper SE for ordinal mean per arm',maxse.round(4))
    for i in [1,2]:
        print(ARM[i],'vs vehicle')
        print('CDF shift, positive means more large sizes, pp',
              np.round(100*(x[0]-x[i]).cumsum()[:-1],3))
        print('Bin difference',round((x[i]-x[0]) @ BINS,4))
        print('Ratio of estimated upper-tail fractions',np.round(x[i,-1]/x[0,-1],2))
        print('Conditional upper SE for ordinal contrast if arms independent',
              round(np.linalg.norm(maxse[[0,i]]),4))
        # With one common assigned score for each bin, score ordering
        # depends only on the cumulative differences at the cutoffs.
        for pixel in [2,4]:
            ep=np.full(10,pixel/1023)
            ep[:2]=4/1023
            def delta(w):
                return interval(v[i],w,ep)-interval(v[0],w,ep)[::-1]
            z=np.stack([delta(BINS>k) for k in range(9)])
            print('Digitization scenario',pixel,'pixels. Ordinal difference limits',delta(BINS).round(4))
            print('Thresholds (square micrometers) remaining positive',800+200*np.flatnonzero(z[:,0]>0))
            print('1800 threshold limits, pp',np.round(z[5]*100,2))
        # Counterexample: equal 200-unit subintervals even in open tails.
        # Set control to upper edges and treatment to lower edges or vice versa.
        # Endpoints can be approached from inside. Difference in mean area.
        print('Example mean area contrast range with tails restricted to 600-800 and 2400-2600',
              ((x[i]-x[0]) @ BINS+np.array([-1,1]))*200)
        print('Illustrative same-bin uniform interpolation, ratios of quartiles')
        def quart(u):return np.interp([.25,.5,.75],np.cumsum(u),800+200*BINS)
        print((quart(x[i])/quart(x[0])).round(4))
    return x


def pixel_check(im):
    # Second reading by local image segmentation, independent of chosen bar
    # heights. Includes a simple check of fully visible grip markers.
    g=np.asarray(im.convert('L'),float)
    x=np.rint(188.7+67.1*BINS).astype(int)
    z=np.array([[1023-np.flatnonzero(np.median(g[720:1024,j-5:j+6],axis=1)[::-1]>175)[0]+.5
        for j in x+k] for k in [-18,0,18]])
    assert np.max(np.abs(z-TOP))<4 and np.max(np.abs(z[:,2:]-TOP[:,2:]))<2
    v=(1021.4-z)
    q=(v/v.sum(axis=1,keepdims=True)) @ BINS
    print('Median-strip bin reading, differences',np.round(q[1:]-q[0],4))
    rgb=np.asarray(im,float)
    r,m,b=rgb.transpose(2,0,1)
    blue=(b-r>70)&(b-m>35)
    dark=np.max(rgb,axis=2)<65
    est={}
    for i,mask in [(0,dark),(1,blue)]:
        for j in range(9):
            xx=round(264.15+j*49.93)
            a=mask[135:374,xx-7:xx+8].sum(axis=1)
            ix=np.flatnonzero(a>=8)
            parts=[z for z in np.split(ix,np.flatnonzero(np.diff(ix)>1)+1) if 6<=len(z)<=15]
            if len(parts)!=1:continue
            v=parts[0]
            est[i,j]=np.average(v+135,weights=a[v])
            assert abs(est[i,j]-GRIP[i,j])<=TOL[i,j]
    print('Matched unambiguous marker centers',len(est))
    for j in (2,7,8):
        print('Week',17+j,'independent gap estimate',round((est[0,j]-est[1,j])/621,4))


if __name__=='__main__':
    im=load(Path(sys.argv[1]),'--fetch' in sys.argv)
    grip()
    size()
    pixel_check(im)
