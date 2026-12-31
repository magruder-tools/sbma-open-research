"""Mouse430_2 I/O for checked historical data only.
Reuses the project's 29 December readers from the neurons study.
Each function is identical to that version except for the optional all-sets selection.
No R code is deserialized. The XDR reads extract fixed strings and coordinates.
"""
import gzip,tarfile,re,struct
import numpy as np
import pandas as pd
from collections import defaultdict
from scipy.ndimage import gaussian_filter1d
from scipy.special import log_ndtr

def parse(b,cel):
    assert b.startswith(b'GeneChip Sequence File') and struct.unpack_from('<i',b,22)[0]==12
    j=26;txt=[]
    for _ in range(4):
        n=struct.unpack_from('<i',b,j)[0]
        assert 0<n<10000
        txt.append(b[j+4:j+4+n]);j+=4+n
    assert txt[:2]==[b'ExpressionStat',b'5.0']
    rows,cols,n,m,qc=struct.unpack_from('<5i',b,j)
    assert (rows,cols,n,m)==(1002,1002,45101,45101)
    j+=20
    ids,counts,types,unused=np.frombuffer(b,dtype='<i4',count=n*4,offset=j).reshape(4,n)
    assert set(types)=={3}
    j+=16*n
    assert b[j:j+10]==b'Mouse430_2'
    assert b[j+256:j+512].split(b'\0')[0].lower().endswith(cel.lower().encode())
    j+=512
    j+=4+struct.unpack_from('<i',b,j)[0]
    # 7 int fields, three float fields, one int call, 52 bytes per pair, 4-byte comparison flag.
    pos=j+np.cumsum(48+52*counts,dtype='int64')
    assert pos[-1]<=len(b) and counts.sum()==496468  # ignore trailing non-expression data
    words=np.frombuffer(b,dtype='<i4',offset=j,count=(pos[-1]-j)//4)
    p=(np.r_[j,pos[:-1]]-j)//4
    assert np.array_equal(words[p],counts) and not np.any(words[(pos-j)//4-1])
    used=words[p+1];pv=words.view('<f4')[p+7];signal=words.view('<f4')[p+9];call=words[p+10]
    assert np.all((pv>=0)&(pv<=1)) and np.isfinite(signal).all() and np.isin(call,[0,1,2,3]).all()
    return signal,pv,call,used,counts

def read(data_path,targets):
    with tarfile.open(data_path) as t:
        with gzip.open(t.extractfile('mouse4302probe/data/mouse4302probe.rda')) as f:
            buf=f.read()
    assert buf.startswith(b'RDX2\nX\n') and len(buf)==33470898
    assert b'Probe.Set.Name' in buf[-256:] and b'sequence' in buf[-256:]
    count=496468
    def strings(offset):
        tag,n=struct.unpack_from('>II',buf,offset)
        assert (tag,n)==(784,count)
        j=offset+8
        for _ in range(n):
            tag,nbytes=struct.unpack_from('>II',buf,j)
            assert tag==262153 and 0<nbytes<120
            yield buf[j+8:j+8+nbytes]
            j+=8+nbytes
    oligos=defaultdict(list)
    for x,name in zip(strings(57),strings(20355314),strict=True):
        if targets is None or name.decode() in targets:
            assert len(x)==25 and re.fullmatch(b'[ACTG]+',x)
            oligos[name.decode()].append(x)
    return oligos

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
