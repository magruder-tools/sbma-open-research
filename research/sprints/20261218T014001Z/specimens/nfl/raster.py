"""P50e. Check group separation by finding marker support in two Figure 1 rasters.
No individual values, cropped images or source images are saved.
"""
from pathlib import Path
from io import BytesIO
from hashlib import sha256
from itertools import groupby
from math import ceil
import csv
import sys
import requests
import numpy as np
import pymupdf
from PIL import Image

here=Path(__file__).resolve().parent
sources=[
    ('publisher','https://mdpi-res.com/d_attachment/life/life-13-01301/article_deploy/html/images/life-13-01301-g001.png',
     '9db005e977adf182a8a03c3debc09fa6a6629d1a52117211d8d0a8961ff57aed'),
    ('pmc','https://pmc-oa-opendata.s3.amazonaws.com/PMC10301889.1/PMC10301889.1.pdf',
     'a373774e4acc6caba07814c629a2a7c34f18844cd1dc256773934c7f8a828d7f')]


def load(i):
    name,url,digest=sources[i]
    if len(sys.argv)>1:
        buf=Path(sys.argv[i+1]).read_bytes()
    else:
        response=requests.get(url,timeout=45)
        response.raise_for_status()
        buf=response.content
    if not i:
        # Delivery compression varies. Verify the actual RGB pixels.
        img=Image.open(BytesIO(buf)).convert('RGB')
        assert img.size==(2611,3798) and sha256(img.tobytes()).hexdigest()==digest
        return np.asarray(img)
    if i:
        assert sha256(buf).hexdigest()==digest, 'Check source version first'
        pdf=pymupdf.open(stream=buf,filetype='pdf')
        ref,=[x[0] for x in pdf[5].get_images() if x[2:4]==(1441,650)]
        buf=pdf.extract_image(ref)['image']
    return np.asarray(Image.open(BytesIO(buf)).convert('RGB'))


def runs(mask):
    out=[]
    for good,ix in groupby(enumerate(mask),key=lambda x: x[1]):
        if good:
            indices=[i for i,v in ix]
            out.append((indices[0],indices[-1]))
    return out


def audit(i,rgb):
    big=i==0
    # Two renderings have different offsets. Use the vertical ticks at 0 and 200.
    axis=391 if big else 225
    y=np.arange(len(rgb))
    black=rgb[:,axis,:].max(axis=1)<65
    ticks=np.array([np.mean(v) for v in runs(black)])[-(6 if big else 5):]
    y0,y200=ticks[-1],ticks[-2]
    assert abs(ticks[-1]-ticks[-3] - 2*(y0-y200))<2
    assert np.max(abs(ticks - (y0 - np.arange(len(ticks))[::-1]*(y0-y200))))<4
    per=(y0-y200)/200
    # Interior of the PMA bar, sampled in three strips. Exclude edge strokes.
    strips=[(734,765),(775,806),(816,846)] if big else [(396,409),(416,431),(437,451)]
    wide,depth,maxheight,skip=(15,19,34,2900) if big else (7,9,17,210)
    # Main red horizontal box edge is thinner than the markers. The thin central
    # stem and SD caps also fail the width or depth rule.
    for color in (15,55,95):
        red=(rgb[:,:,0]>194)&(rgb[:,:,1]<color)&(rgb[:,:,2]<color)
        # Horizontal error-bar caps provide a check on axis and group.
        band=red[:,strips[0][0]:strips[-1][1]].sum(axis=1)
        widebars=runs((y>=skip)&(y<y0-10*per)&(band>(53 if big else 24)))
        top,bottom=[np.mean(v) for v in (widebars[0],widebars[-1])]
        center=(y0-(top+bottom)/2)/per
        spread=(bottom-top)/(2*per)
        assert abs(center-176.5)<4 and abs(spread-153.5)<4
        # Only a lower count. Joined vertical runs require at least ceil(length/
        # maxheight) markers. Separated runs are counted once each.
        blocks=[]
        for x0,x1 in strips:
            mask=(red[:,x0:x1].sum(axis=1)>wide)&(y>=skip)
            blocks.append([(a,b) for a,b in runs(mask) if b-a+1>=depth])
        assert [len(z) for z in blocks]==[1,4,1]
        solo=[v-u+1 for u,v in blocks[1]]
        joined=[group[0][1]-group[0][0]+1 for group in (blocks[0],blocks[2])]
        assert max(solo)<maxheight<min(joined)
        assert min(a-v for (u,v),(a,b) in zip(blocks[1],blocks[1][1:]))>=3
        # Require spatial separation of strips at the marker positions. A single
        # square at the same x cannot account for adjacent columns.
        min_width=wide+1
        gap=min(strips[j+1][0]-strips[j][1] for j in range(2))
        assert 2*min_width+gap>maxheight
        count=sum(ceil((b-a+1)/maxheight) for z in blocks for a,b in z)
        assert count==8
        # Even the lowest ink in those runs is above 60, with adverse calibration
        # error on the tick centers and an extra error on the marker edge.
        err=2 if big else 1
        floor=(y0-err-max(b for z in blocks for a,b in z)-err)*200/(y0-y200+2*err)
        assert floor>60
        # The main study's cutoff. Allow the same errors for calibration.
        high=y0-err-100.3*(y0-y200+2*err)/200
        low=y0+err-100.3*(y0-y200-2*err)/200
        # Isolated squares: count if center is outside the uncertain band.
        above=sum((a+b)/2+err<high for a,b in blocks[1])
        below=sum((a+b)/2-err>low for a,b in blocks[1])
        # One square has to extend to the bottom of each joined region.
        below+=sum(z[0][1]-maxheight/2-err>low for z in (blocks[0],blocks[2]))
        yield dict(render=sources[i][0],color_limit=color,n_min=count,
                   max_isolated_height=max(solo),min_joined_height=min(joined),
                   allowed_height=maxheight,mean_check=round(center,2),
                   sd_check=round(spread,2),above60_min=count,above100_3_min=above,
                   above100_3_max=8-below)


if __name__=='__main__':
    assert len(sys.argv) in (1,3)
    rows=[r for i in range(2) for r in audit(i,load(i))]
    with open(here/'support.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print('Verified group counts at',len(rows),'settings.')
