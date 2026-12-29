"""RMA-style sensitivity, distinct from the paper's software.
Uses anonymized public mouse arrays and summarized expression information only.
"""
from chp import *
from probe_identity import read
from probes import transcriptome
from scipy.ndimage import gaussian_filter1d
from scipy.special import log_ndtr
import bisect

def coords(path):
    with tarfile.open(path) as t:
        with gzip.open(t.extractfile('mouse4302probe/data/mouse4302probe.rda')) as f:buf=f.read()
    n=496468
    def vector(i):
        assert struct.unpack_from('>II',buf,i-4)==(13,n)
        return np.frombuffer(buf,dtype='>i4',count=n,offset=i+4).astype(int)
    x=vector(16383558);y=vector(18369438)
    assert x.min()>=0 and y.min()>=0 and max(x.max(),y.max())<1002
    position=x+1002*y
    assert len(np.unique(position))==n
    px=20355322
    order=[]
    for i in range(n):
        k,j=struct.unpack_from('>II',buf,px)
        assert k==262153 and 0<j<120
        order.append(buf[px+8:px+8+j].decode())
        px+=8+j
    return position,np.asarray(order)

def cel(t,member,xy):
    with gzip.open(t.extractfile(member)) as f:
        for _ in range(200):
            if f.readline().strip()==b'[INTENSITY]':break
        assert f.readline().strip()==b'NumberCells=1004004'
        assert f.readline().startswith(b'CellHeader=X')
        a=pd.read_csv(f,header=None,sep='\t',nrows=1004004,usecols=[0,1,2]).to_numpy()
    assert np.array_equal(a[:,0]+1002*a[:,1],np.arange(1004004))
    return a[xy,2]

def mode(v):
    # Binned Gaussian-smoothed peak. Restrict the grid, not the fitted number of cells.
    high=np.quantile(v,.99);low=v.min()
    bw=.9*min(np.std(v,ddof=1),np.subtract(*np.percentile(v,[75,25]))/1.34)*len(v)**(-.2)
    y,b=np.histogram(v,bins=8192,range=(low,high))
    k=gaussian_filter1d(y.astype(float),max(.5,bw/(b[1]-b[0])),mode='constant').argmax()
    return .5*(b[k]+b[k+1])

def correction(x):
    initial=mode(x)
    mu=mode(x[x<initial])
    v=x[x<mu]-mu
    sd=np.sqrt(2*np.sum(v**2)/(len(v)-1))
    lam=1/mode(x[x>mu]-mu)
    a=x-mu-sd**2*lam
    t=a/sd
    y=a+sd*np.exp(-.5*t*t-.5*np.log(2*np.pi)-log_ndtr(t))
    assert np.isfinite(y).all() and (y>0).all()
    return y,(mu,sd,lam)

def polish(a):
    # Probe rows by 21 arrays, median polish for additive effects.
    x=a.copy();u=np.zeros(len(x));v=np.zeros(x.shape[1]);overall=0.
    old=0.
    for _ in range(10):
        m=np.median(x,axis=1);u+=m;x-=m[:,None]
        h=np.median(v);overall+=h;v-=h
        m=np.median(x,axis=0);v+=m;x-=m
        h=np.median(u);overall+=h;u-=h
        new=np.abs(x).sum()
        if new==0 or abs(new-old)<.01*new:break
        old=new
    assert np.allclose(x+overall+v+u[:,None],a)
    return overall+v

def quantiles(Y,target):
    # Mean order statistic across arrays, mid-rank interpolation at tied intensities.
    avg=np.sort(Y,axis=0).mean(1)
    jj=np.arange(len(avg))
    def one(v):
        s=np.sort(v);q=v[target]
        idx=.5*(np.searchsorted(s,q,side='left')+np.searchsorted(s,q,side='right')-1)
        return np.interp(idx,jj,avg)
    return np.stack([one(v) for v in Y.T],axis=1)

def run(folder,out):
    f=files(folder,{'GSE39865','aux','GPL1261','mouse102'})
    tags,m,x,md=parts(f)
    names=annotation(f)
    target={k:names[k] for k in x.index if names.get(k) in GENES}
    raw=f['mouse4302probe_2.18.0.tar.gz']
    xy,sym=coords(raw)
    key='1421799_at'
    sln=read(raw,[key])[key]
    seq,starts,info=transcriptome(f['Mus_musculus.GRCm38.cdna.all.fa.gz'])
    ok=[]
    for v in sln:
        j=seq.find(v)
        ok.append(j>=0 and info[bisect.bisect_right(starts,j)-1][1]=='Uts2')
    assert sum(ok)==10
    del seq,starts,info
    sel=np.isin(sym,list(target))
    assert set(sym[sel])==set(target)
    A=[];adj=[];qc=[]
    with tarfile.open(f['GSE39865_RAW.tar']) as t:
        for i,member in enumerate(md['supplementary_file'][0]):
            col=cel(t,member.rsplit('/',1)[-1],xy)
            a,(mu,sd,rate)=correction(col)
            A.append(col);adj.append(a)
            qc.append(dict(tag=tags[i],background=mu,sigma=sd,rate=rate,min_pm=col.min(),median_pm=np.median(col)))
            print(tags[i],len(col),round(mu,1),round(sd,1),flush=True)
    rows=[];probe=[]
    v=sym[sel]
    for scale,cols in [('PM',A),('approx_RMA',adj)]:
        normalized=np.log2(quantiles(np.stack(cols,axis=1),sel))
        for k,name in target.items():
            y=normalized[v==k]
            for i,t in enumerate(tags):
                for j,l in enumerate(y[:,i]):
                    probe.append(dict(measure=scale,probe=k,gene=name,tag=t,number=j+1,value=l,
                                      exact=ok[j] if k==key else None))
            for how,Y in ([('all',y),('exact',y[ok])] if k==key else [('all',y)]):
                z=polish(Y)
                for i,t in enumerate(tags):
                    rows.append(dict(measure=scale,probe=k,gene=name,tag=t,subset=how,log2=z[i],median=np.median(Y[:,i])))
    write(out,'cel_qc',qc);write(out,'cel_summary',rows)
    for s in ('PM','approx_RMA'):
        write(out,'cel_probes_'+s,[k for k in probe if k['measure']==s])

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable checks')
    run(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else HERE/'results')
