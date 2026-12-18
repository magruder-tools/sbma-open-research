"""P63d. Is the displayed quadriceps information in the first two
gene groups separable? Read the published image without redistributing it.
"""
from pathlib import Path
import io,hashlib,sys,requests
from itertools import combinations
import numpy as np
from PIL import Image
import pymupdf
from scipy.ndimage import label,find_objects,map_coordinates
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist

SOURCES={
    'PMC13031173.pdf':('https://europepmc.org/articles/PMC13031173?pdf=render',7),
    'qt4rd6z4v0.pdf':('https://escholarship.org/content/qt4rd6z4v0/qt4rd6z4v0.pdf',8)}
PUBLISHED='6e543016af002a22c3a9adae6d9499f1d8a61518d2ca2d42ac0cc1bf7805828d'
LABEL=['ATP2A1','Casq1','Casq2','Acta1','Myh4']


def load(d,fetch=False):
    d.mkdir(exist_ok=True,parents=True)
    ims=[]
    for name,(url,page) in SOURCES.items():
        src=d/name
        if fetch and not src.exists():
            response=requests.get(url,timeout=90);response.raise_for_status();payload=response.content
            assert payload.startswith(b'%PDF')
            src.write_bytes(payload)
        with pymupdf.open(src) as doc:
            images=doc[page].get_images()
            assert len(images)==1 and images[0][2:4]==(2000,1176)
            assert '1245' in doc[page].get_text()
            data=doc.extract_image(images[0][0])['image']
        assert hashlib.sha256(data).hexdigest()==PUBLISHED
        ims.append(data)
    assert len(set(ims))==1
    return Image.open(io.BytesIO(data))


def dots(g,cutoff):
    x0=1230;y0=720
    z,n=label(g[y0:1020,x0:1800]<cutoff)
    v=[]
    for j,(r,c) in enumerate(find_objects(z)):
        if 4<=r.stop-r.start<=8 and 4<=c.stop-c.start<=8:
            y,x=np.nonzero(z==j+1)
            if 16<=len(y)<=49:v.append((x.mean()+x0,y.mean()+y0))
    return np.array(v)


def compare(im):
    g=np.asarray(im.convert('L'),float)
    step=112.7
    middle=1281+step*np.arange(5)
    # Match only isolated point-like marks. A dot touching an error
    # bar, outline or another dot will often be omitted.
    print('threshold pair counts matched_within_one_pixel max_distance_of_matches')
    for cutoff in [60,105,135]:
        p=dots(g,cutoff)
        q=[p[np.abs(p[:,0]-a)<51]-[a,0] for a in middle]
        for i,j in combinations(range(5),2):
            dist=cdist(q[i],q[j])
            a,b=linear_sum_assignment(np.minimum(1,dist))
            ds=dist[a,b]
            good=ds[ds<=1]
            print(cutoff,LABEL[i],LABEL[j],len(q[i]),len(q[j]),len(good),
                  np.round(good.max(),3) if len(good) else '-')
    # Compare whole informative strips. All pairs, same width, height
    # and nominal spacing. Omit common bar bases, labels, legends and axes.
    def patch(cx):
        y,x=np.mgrid[730:974,-49:50]
        return map_coordinates(g,[y,x+cx],order=1)
    print('pair mean_abs_grayscale_error grayscale_correlation')
    for i,j in combinations(range(5),2):
        a,b=map(patch,[middle[i],middle[j]])
        print(LABEL[i],LABEL[j],round(np.abs(a-b).mean(),2),
              round(np.corrcoef(a.ravel(),b.ravel())[0,1],5))


def thumb(d,fetch):
    f=d/'ddaf074f5.jpg'
    url='https://cdn.ncbi.nlm.nih.gov/pmc/blobs/3a6c/13031173/386862fd46fe/ddaf074f5.jpg'
    if fetch and not f.exists():
        response=requests.get(url,timeout=90);response.raise_for_status();payload=response.content
        assert payload.startswith(bytes([255,216]))
        f.write_bytes(payload)
    assert hashlib.sha256(f.read_bytes()).hexdigest()=='ef4ea846e73217d12326d09c047089af538da4e424aa88af864e018e17f75292'
    g=np.asarray(Image.open(f).convert('L'),float)
    print('PMC thumbnail correlations')
    def small(i):
        y,x=np.mgrid[730:974,-49:50]
        return map_coordinates(g,[(y+.5)*392/1176-.5,(x+.5+1281+112.7*i)*666/2000-.5],order=1)
    for i,j in combinations(range(5),2):
        a,b=small(i),small(j)
        print(LABEL[i],LABEL[j],round(np.corrcoef(a.ravel(),b.ravel())[0,1],4))


if __name__=='__main__':
    d=Path(sys.argv[1]);fetch='--fetch' in sys.argv
    compare(load(d,fetch))
    thumb(d,fetch)
