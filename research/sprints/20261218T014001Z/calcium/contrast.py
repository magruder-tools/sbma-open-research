"""P61n. Descriptive group-region contrast from two published, compressed display images.
Measure all pixels in the boxes or common inset variants, never individual lanes.
Do not use these numbers as densitometry, linear exposures or a quantitative fold estimate.
"""
from report import *
from PIL import Image


def signals(doc,k,boxes):
    p=doc[6]
    image=np.asarray(Image.open(io.BytesIO(doc.extract_image(k)['image'])).convert('L'),dtype=float)
    height,width=image.shape
    surface,transform=p.get_image_rects(k,transform=True)[0]
    assert transform.b==transform.c==0 and transform.a>0 and transform.d>0
    xx=(np.arange(width)+.5)*transform.a/width+transform.e
    yy=(np.arange(height)+.5)*transform.d/height+transform.f
    def cut(x,y,u,v):
        return image[np.ix_((yy>=y)&(yy<v),(xx>=x)&(xx<u))]
    r=[]
    for g,(x,y,u,v) in enumerate(boxes):
        for inset,dy in itertools.product([0,5,10],[-4,0,4]):
            patch=cut(x+inset,y+dy,u-inset,v+dy)
            assert patch.shape[0]>=39
            up=cut(x+inset,y+dy-17,u-inset,y+dy-3)
            below=cut(x+inset,v+dy+3,u-inset,v+dy+17)
            assert min(up.shape[0],below.shape[0])>=6
            refs={'patch_q80':np.quantile(patch,.8),'patch_q95':np.quantile(patch,.95),
                  'up':np.median(up),'down':np.median(below),'outer':np.median(np.r_[up,below])}
            for how,bg in refs.items():
                for floor in [0,50,100,150]:
                    # Deliberately downweight very dark pixels. No reconstruction of saturation.
                    z=np.clip(bg-np.maximum(patch,floor),0,None)
                    for sum_mode,val in [('mean',z.mean()),('sum',z.sum())]:
                        r.append([g,inset,dy,how,floor,sum_mode,bg,float((patch<=2).mean()),val])
    a=pd.DataFrame(r,columns='arm inset dy background floor mode reference black signal'.split())
    cols=list(a.columns[1:6])
    t=a.pivot(index=cols,columns='arm',values='signal')
    q=a.pivot(index=cols,columns='arm',values='black')
    print('Image',k,'Near-black fraction per region min/max',q.min().to_list(),q.max().to_list())
    return (t[1]/t[0].replace(0,np.nan)).where(t[1]>0)


def test(folder,out):
    inputs(folder)
    with zipfile.ZipFile(folder/'march.zip')as z:
        d=pymupdf.open(stream=z.read('uncropped file.pdf'),filetype='pdf')
    # Check image IDs and use printed region outlines, sorted bottom to top and left to right.
    assert {x[0]for x in d[6].get_images()}=={33,34}
    boxes=[x['rect']for x in d[6].get_drawings()if x['type']=='s' and x['rect'].width>180]
    assert len(boxes)==4
    def group(is_lower):
        return sorted([b for b in boxes if (b.y0>300)==is_lower],key=lambda x:x.x0)
    sln=signals(d,33,group(True));load=signals(d,34,group(False))
    a=pd.DataFrame({'SLN':sln,'Ponceau':load,'ratio_of_ratios':sln/load}).reset_index()
    assert len(a)==360
    out.mkdir(parents=True,exist_ok=True)
    a.to_csv(out/'contrast.csv',index=False,float_format='%.9g')
    for v in ['SLN','Ponceau','ratio_of_ratios']:
        print(v,a[v].notna().sum(),(a[v]>1).sum(),a[v].min(),a[v].median(),a[v].max())
    print(a.query('dy==0 and inset==0 and floor==0').to_string(index=False))
    print(a.groupby(['mode','floor']).SLN.agg(['min','max']).round(3))
    print(a.groupby(['background']).Ponceau.agg(['min','max']).round(3))


if __name__=='__main__':test(*map(Path,sys.argv[1:3]))
