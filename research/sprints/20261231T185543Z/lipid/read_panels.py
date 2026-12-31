"""Extract aggregate graphic information from the licensed source PDFs in memory.
No annotated plots or observations are written out. See README for source credit.
"""
from pathlib import Path
from io import BytesIO
import csv, hashlib
import numpy as np
from scipy.ndimage import maximum_filter
from scipy.signal import fftconvolve
from PIL import Image
import pymupdf

HERE=Path(__file__).resolve().parent
# S3C left, S3C right, 5C left, 5C right. The bounds use zero-based raster positions.
CROP=[(162,616,1150,1530),(711,1160,1150,1530),(163,651,1200,1620),(740,1227,1200,1620)]
# Native grid line centers, approximated to subpixel resolution.
X_TICKS=[[207.16,279.74,352.15,424.6,497.08,569.49],
         [738.73,810.43,881.96,953.63,1025.23,1097],
         [199.1,276.54,353.5,430.61,507.93,585],
         [746.87,814,881.06,948.77,1015.98,1083.5,1150.92,1218.45]]
Y_TICKS=[[1167.13,1203.10,1238.65,1274.52,1310.53,1346.60,1382.36,1417.91,1453.51,1489,1525.03],
         [1170.93,1206,1240.94,1276.34,1311.6,1347,1381.76,1417,1452.15,1487,1522.49],
         [1223,1271.69,1320,1368.3,1417,1465.5,1513.72,1562.37,1611],
         [1224,1272.97,1322,1371.86,1421.12,1470.14,1520,1569.01,1617.5]]

def image(src,folder):
    main=src["file"]=="PMC13161591.pdf"
    raw=(Path(folder)/src["file"]).read_bytes()
    assert hashlib.sha256(raw).hexdigest()==src['sha256']
    with pymupdf.open(stream=raw,filetype="pdf") as pdf:
        page=pdf[7 if main else 0]
        ref,=page.get_images()
        img=Image.open(BytesIO(pdf.extract_image(ref[0])['image']))
        assert img.size==((1238,2431) if main else (1180,2310))
        return np.asarray(img.convert('RGB'))

def circle_centers(im,j,sign,threshold,region=None):
    # Blue marker = -1, orange = 1. Black regression and gray bands have low chroma.
    x0,x1,y0,y1=CROP[j] if region is None else region
    crop=im[y0:y1,x0:x1,:].astype(float)
    color=(crop[:,:,0]-crop[:,:,2])*sign
    axis=np.arange(-13,14)
    r=np.hypot(axis[:,None],axis[None,:])
    radius=8.1 if j<2 else 8.7
    # A narrow negative annulus distinguishes touching disks of the same color.
    kernel=np.where(r<=radius,1,np.where(r<radius+2.5,-.65,0))
    score=fftconvolve((color>threshold).astype(float),kernel,mode='same')/(kernel==1).sum()
    score=score.round(8)
    peaks=np.where((score>.28)&(score==maximum_filter(score,9)))
    ranked=sorted([(float(score[y,x]),x+x0,y+y0) for y,x in zip(*peaks)],reverse=True)
    acc=[]
    for s,x,y in ranked:
        if all((x-u)**2+(y-v)**2>7**2 for u,v in acc):
            acc.append((x,y))
    return np.array(sorted(acc))

def extract(folder,threshold=45):
    with (HERE/'sources.tsv').open() as f:
        src={r['file']:r for r in csv.DictReader(f,delimiter='\t')}
    imgs=[image(src[name],folder) for name in ['jcn-22-327-s003.pdf','PMC13161591.pdf']]
    out=[]
    for j in range(4):
        xs=np.polyfit(X_TICKS[j],np.arange(len(X_TICKS[j]))*100+(-400 if j==3 else 200),1)
        ys=np.polyfit(Y_TICKS[j],np.arange(len(Y_TICKS[j]))*(-5)+(95 if j>=2 else 100),1)
        arr=[]
        for sign,n in [(-1,12),(1,8)]:
            xy=circle_centers(imgs[j//2],j,sign,threshold)
            assert len(xy)==n,(threshold,j,sign,len(xy))
            x=np.polyval(xs,xy[:,0])
            y=np.polyval(ys,xy[:,1])
            assert abs(y-np.rint(y)).max()<.45,(threshold,j,sign)
            arr.extend(zip(x,np.rint(y),np.full(n,sign)))
        out.append(np.array(arr))
    return out
