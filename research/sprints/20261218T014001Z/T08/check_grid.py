"""Aggregate grid diagnostics on a published ROC figure. No image or individual rows saved."""
from pathlib import Path
from io import BytesIO
from urllib.request import urlopen
import hashlib, argparse, csv, subprocess
import numpy as np
from PIL import Image
P=Path(__file__).resolve().parent
sources={
'publisher':(
'https://mdpi-res.com/neurolint/neurolint-17-00080/article_deploy/html/images/neurolint-17-00080-g001.png',
'b4a2caaf66e91f46ad97782b3b0aa365d27d7d3b59ba8cf0302b36329e436021'),
'pmc':(
'https://cdn.ncbi.nlm.nih.gov/pmc/blobs/afe2/12195735/430f9cf8802e/neurolint-17-00080-g001.jpg',
'49b74c7bb7c992dcd4326e995f21f627169a9473e8d91457a103f0d310e0962a')}

def positions(mask,min_run):
    # Collapse contiguous columns carrying a vertical step, or rows for horizontal.
    columns=[]
    for i,y in enumerate(mask):
        w=np.flatnonzero(y)
        if len(w)<min_run: continue
        if max(map(len,np.split(w,np.flatnonzero(np.diff(w)>2)+1)))>=min_run:
            columns.append(i)
    return np.array([np.mean(g)+.5 for g in np.split(columns,np.flatnonzero(np.diff(columns)>1)+1)])

def grid_distance(t,origin,span,n):
    v=(t-origin)*n/span
    errors=abs(v-np.rint(v))*span/n
    return float(np.sqrt(np.mean(errors**2)))

def extract(raw):
    d=np.asarray(Image.open(BytesIO(raw)).convert('RGB')).astype(np.int16)
    R,G,B=np.moveaxis(d,-1,0)
    h,w=d.shape[:2]
    sx,sy=w/753,h/440
    colors=[('TUG',(G-R>43)&(G-B>22)&(B<154)),('ankle',(B-G>22)&(B-R>58)&(G>90))]
    for curve,mask in colors:
        # Mask legend, tick labels and the three thick cutoff markers.
        mask[round(221*sy):,round(210*sx):]=False
        mask[:,:round(75*sx)]=False
        mask[round(378*sy):,:]=False
        mask[round(121*sy):round(157*sy),round(282*sx):round(409*sx)]=False
        for nmin in (7,9,12):
            for axis,img,origin,span,unit in [('x',mask.T,84.5,640,sx),
                                               ('y',mask,24 if curve=='TUG' else 40,
                                                        345 if curve=='TUG' else 330,sy)]:
                t=positions(img,nmin*(sy if axis=='x' else sx))/unit
                ranking=sorted((grid_distance(t,origin,span,i),i) for i in range(2,33))
                rms18,rms32=(grid_distance(t,origin,span,i) for i in (18,32))
                # Check a 2-pixel tolerance in curve origin and full span.
                wins18=wins32=0
                for a in range(-2,3):
                    for b in range(-2,3):
                        r,s=(grid_distance(t,origin+a,span+b,i) for i in (18,32))
                        wins18+=int(r<s)
                        wins32+=int(r>s)
                yield curve,axis,nmin,len(t),ranking[0][1],round(rms18,4),round(rms32,4),wins18,wins32

def main():
    parser=argparse.ArgumentParser()
    for source in sources: parser.add_argument('--'+source,type=Path)
    args=parser.parse_args()
    rows=[]
    for src,(url,digest) in sources.items():
        file=getattr(args,src)
        if file:
            raw=file.read_bytes()
        else:
            try:
                with urlopen(url,timeout=60) as response:
                    raw=response.read()
            except OSError:
                raw=subprocess.check_output(['curl','-fsSL','--max-time','60',url])
        content=Image.open(BytesIO(raw)).convert('RGB').tobytes() if src=='publisher' else raw
        if hashlib.sha256(content).hexdigest()!=digest: raise ValueError('Figure changed. Review pixel masks.')
        for row in extract(raw):
            rows.append([src,*row])
    with (P/'grid.csv').open('w',newline='') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow('source curve axis min_line_px segments best_grid_2_to_32 rms_px_n18 rms_px_n32 wins_n18_of25 wins_n32_of25'.split())
        out.writerows(rows)
    print('Both images checked.')
if __name__=='__main__':main()
