"""R06. Read two published figures and a public table. Aggregate output only."""
from pathlib import Path
from PIL import Image
from bs4 import BeautifulSoup
from math import sqrt,asin,acos,cos,pi,factorial
import sys,itertools,hashlib,csv,tempfile,subprocess
import numpy as np
from scipy import ndimage as nd
from scipy.stats import t, pearsonr, spearmanr, kendalltau
ROOT=Path(__file__).resolve().parent
# Fixed bounds on plot interiors in original PDF images (y0,y1,x0,x1).
BOX={'B':(55,609,956,1562),'C':(799,1331,146,780),'D':(798,1330,961,1590),
     'E':(1588,2124,160,775),'F':(1588,2122,970,1592),
     '2A':(91,335,154,519),'2B':(91,335,684,1048)}
FILENAMES=[
    '5d2261e08495806d0d78ca38e2046c7607db7774e7c34646dd80c8b4f8381c7d',
    'a828095169c7bb8cae2bc9e91d3f67df1c9295442a0493af68b29310206affa0',
    '5d9a3e0bb54254937ccf9d813e8d9c75cf00ffcaea561782aa044e27e5925858']


def save(path,rows):
    with open(ROOT/path,'w',newline='') as f:
        out=csv.DictWriter(f,fieldnames=list(rows[0]))
        out.writeheader()
        for r in rows:out.writerow({k:round(float(v),10) if isinstance(v,(float,np.floating)) else v for k,v in r.items()})


def read_pdf(path,page,shape):
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as work:
        base=Path(work)/'fig'
        subprocess.run(['pdfimages','-f',str(page),'-l',str(page),'-j',str(path),str(base)],check=True)
        a=np.asarray(Image.open(str(base)+'-000.jpg').convert('L'))
        assert a.shape==shape
    return a


def lab_data(path):
    table=BeautifulSoup(Path(path).read_bytes(),'xml').select_one('table')
    hdr=[x.get_text(' ',strip=True) for x in table.select('tr')[0].select('th')]
    assert all(hdr[j].startswith(k) for j,k in [(8,'ALT'),(10,'GGT'),(14,'Liver Dome')])
    data=[]
    for rec in table.select('tr')[1:]:
        cells=rec.select('td')
        def num(j):
            x=cells[j].get_text(' ',strip=True)
            return np.nan if x.startswith(('#','N/A')) else float(x)
        data.append([num(j) for j in [8,10,14]])
    out=np.array(data)
    assert (np.isfinite(out).sum(axis=0)==[13,13,11]).all()
    return out


def marks(img,panel,radius,threshold,method):
    y0,y1,x0,x1=BOX[panel]
    d=nd.distance_transform_edt(img[y0:y1,x0:x1]<threshold)
    k=d>radius
    if method=='peaks':
        k&=(d==nd.maximum_filter(d,9 if panel.startswith('2') else 11))
    ids,n=nd.label(k,np.ones((3,3)))
    if not 3<=n<=55:return None,n
    i,j=np.nonzero(ids)
    lab=ids[i,j]
    w=1./np.bincount(lab)[lab]
    # Transient symbol centers, never written out or linked to any source rows.
    return np.stack([np.bincount(lab,v*w)[1:] for v in (j+x0,-i-y0)]).T,n


def units(z,name):
    if name=='B':return (z-[948,-619])*[50/630.,80/564.]
    if name=='2A':return (z-[149.25,-337])*[50/373.5,80/249.]
    if name=='2B':return (z-[679.5,-337])*[50/372.7,50/249.]
    return z


def rxy(z):return np.corrcoef(z.T)[0,1]
def prob(r,n):return 2*t.sf(abs(r)*sqrt((n-2)/(1-r*r)),n-2)


def record(label,panel,z,count):
    row=dict(source=label,panel=panel,components=count,r=None,R_squared=None,
             P_if_independent=None,mean_x=None,mean_y=None,SD_x=None,SD_y=None)
    if z is not None:
        r=rxy(z)
        row.update(r=r,R_squared=r*r,P_if_independent=prob(r,len(z)))
        if panel in ['B','2A','2B']:
            row.update(mean_x=z[:,0].mean(),mean_y=z[:,1].mean(),
                       SD_x=z[:,0].std(ddof=1),SD_y=z[:,1].std(ddof=1))
    return row


def angle_interval(z,err):
    # Pixel errors bounded separately in each coordinate of every symbol.
    delta=sum(asin(min(1.,sqrt(len(z))*err/np.linalg.norm(v-v.mean()))) for v in z.T)
    theta=acos(rxy(z))
    return cos(min(pi,theta+delta)),cos(max(0,theta-delta))


def perm_hist(n):
    # Exact distribution of sum of squared rank differences under independent
    # uniform pairing of the two distinct rank vectors.
    width=n*(n-1)**2+1
    assert factorial(n)<2**63
    init=np.zeros(width,dtype=np.int64)
    init[0]=1
    hist={0:init}
    for i in range(n):
        next_h={}
        for tag,past in hist.items():
            for j in range(n):
                k=1<<j
                if k&tag:continue
                a=(i-j)**2
                if tag+k not in next_h:next_h[tag+k]=np.zeros_like(init)
                next_h[tag+k][a:]+=past[:width-a]
        hist=next_h
    result=hist[(1<<n)-1]
    assert result.sum()==factorial(n)
    return result


def possible_ranks(v,err):
    # All linear extensions of the partial order forced by separated
    # coordinate intervals. Permit exact boundary ties in either direction.
    masks=[sum(1<<int(j) for j in np.flatnonzero(v+2*err<x)) for x in v]
    a=np.zeros(len(v),dtype=int)
    saved=[]
    def visit(mask,rank):
        if rank==len(v):
            saved.append(a.copy())
            return
        for i,m in enumerate(masks):
            if not ((mask&(1<<i)) or (m&~mask)):
                a[i]=rank
                visit(mask+(1<<i),rank+1)
    visit(0,0)
    return np.array(saved)


def robustness(z):
    n=len(z)
    assert n==13
    # Near ties can change order. This is an envelope for untied rank tests.
    hist=perm_hist(n)
    rho=1-6*np.arange(len(hist))/(n*(n*n-1))
    def exact(v):
        return hist[np.abs(rho)+1e-12>=abs(v)].sum()/factorial(n)
    out=[]
    for e in [0,1,2,3,4]:
        x,y=[possible_ranks(t,e) for t in z.T]
        r=1-6*((x[:,None,:]-y[None,:,:])**2).sum(axis=-1)/(n*(n*n-1))
        lo,hi=angle_interval(z,e)
        more=[angle_interval(np.vstack((z,t)),e) for t in z]
        out.append(dict(pixel_radius=e,r_low=lo,r_high=hi,
            single_hidden_overlap_low=min(v[0] for v in more),
            single_hidden_overlap_high=max(v[1] for v in more),
            orders=len(x)*len(y),spearman_min=r.min(),spearman_max=r.max(),
            exact_two_sided_P_min=exact(r.max()),exact_two_sided_P_max=exact(r.min())))
    save('rank.csv',out)
    print('rank',out[0],out[2])
    print('reference rank statistics',spearmanr(*z.T).statistic,kendalltau(*z.T))
    drops=[]
    for k in range(4):
        sets=[np.delete(z,ids,axis=0) for ids in itertools.combinations(range(n),k)]
        v=np.array([rxy(u) for u in sets])
        restricted=rxy(np.delete(z,z[:,0].argsort()[-k:],axis=0)) if k else v[0]
        wider=[angle_interval(u,2.) for u in sets]
        drops.append(dict(omitted=k,sets=len(v),r_min=v.min(),r_max=v.max(),
            not_below_point05=sum(prob(r0,n-k)>=.05 for r0 in v),
            excluding_largest_liver_values=restricted,
            min_allowing_two_pixels=min(l for l,h in wider),
            max_allowing_two_pixels=max(h for l,h in wider)))
    save('influence.csv',drops)


def line(a):
    y0,y1,x0,x1=BOX['B']
    b=a[y0:y1,x0:x1]<125
    ids,n=nd.label(b,np.ones((3,3)))
    i,j=np.nonzero(ids==(np.bincount(ids.ravel())[1:].argmax()+1))
    slope=np.polyfit(j,-i,1)[0]*80/50*630/564
    print('slope',slope,'r by Table 2',slope*14/24,
          'range at rounded SDs',slope*13.5/24.5,slope*14.5/23.5)


def figures(a,b,lab):
    simple=[]
    grid=[]
    for k in BOX:
        year22=k.startswith('2')
        src=b if year22 else a
        rad,method=(3,'peaks') if year22 else (5,'erosion')
        pts,n=marks(src,k,rad,125,method)
        row=record('primary_'+method,k,units(pts,k),n)
        if k=='B':
            assert n==13
            robustness(pts)
            line(src)
        if year22:assert n=={'2A':11,'2B':13}[k]
        simple.append(row)
        for m,h,d in itertools.product(['erosion','peaks'],[60,95,125,155,180],
                    [2.5,3,3.5,4] if year22 else [4.5,5,5.5,6,6.5,7,8]):
            z,n=marks(src,k,d,h,m)
            data=record(m,k,units(z,k) if z is not None else None,n)
            grid.append(dict(radius=d,cut=h,**data))
    for k,j in [('2A',2),('2B',0)]:
        obs=lab[:,[1,j]]
        z=obs[np.isfinite(obs).all(axis=1)]
        row=record('printed_table',k,z,len(z))
        rr,p=pearsonr(*z.T)
        assert abs(rr-row['r'])<1e-12 and abs(p-row['P_if_independent'])<1e-12
        simple.append(row)
    save('figures.csv',simple)
    save('settings.csv',grid)
    for k in BOX:
        items=[x for x in grid if x['panel']==k and x['source']=='peaks' and x['r'] is not None]
        print(k,sorted(set(t['components'] for t in items)),min(t['r'] for t in items),max(t['r'] for t in items))


if __name__=='__main__':
    assert len(sys.argv)==4 and __debug__
    for path,digest in zip(sys.argv[1:],FILENAMES):
        assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==digest
    figures(read_pdf(sys.argv[1],5,(2261,1612)),
            read_pdf(sys.argv[2],4,(440,1201)),lab_data(sys.argv[3]))
