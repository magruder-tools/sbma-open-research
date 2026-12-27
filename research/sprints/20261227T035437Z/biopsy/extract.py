"""Read aggregate color counts from slides 13 and 15, without exporting images.
Usage: python extract.py investor.pdf [output_directory]
Requires PyMuPDF and Pillow. See README for primary material and locators.
"""
import csv,hashlib,io,sys
from pathlib import Path
from statistics import median
import fitz
from PIL import Image

HASH='8cf08e63bc884addb38ae0cf48c86f0057551d4d89f7ce42a0dd5dca1539ba40'


def chart(document,page,size):
    match=[d['xref'] for d in document[page-1].get_image_info(xrefs=True)
           if (d['width'],d['height'])==size]
    assert len(match)==1
    raw=document.extract_image(match[0])['image']
    return Image.open(io.BytesIO(raw)).convert('RGB')


def regions(bitmap,x,minsep):
    # Work on the unrotated embedded charts. Blue = treatment, green = placebo.
    rows=[]
    for y in range(245 if bitmap.width==510 else 200,756):
        r,g,b=bitmap.getpixel((x,y))
        if b-max(g,r)>minsep:group='treated'
        elif min(g,b)-r>minsep and g>b:group='placebo'
        else:continue
        if not rows or rows[-1][2]!=group or y!=rows[-1][1]+1:
            rows.append([y,y,group])
        else:rows[-1][1]=y
    rows=[v for v in rows if v[1]-v[0]>=6]
    assert len(rows)==23, (x,minsep,len(rows))
    return [((a+b)/2,group) for a,b,group in rows]


def orange_line(bitmap,x):
    line=[]
    for y in range(400,530):
        r,g,b=bitmap.getpixel((x,y))
        if r>200 and r-g>65 and g-b>55:line.append(y)
    assert line and max(line)-min(line)<9
    return median(line)


def measure(bitmap,x,offset,separation):
    groups=regions(bitmap,x+offset,separation)
    cut=orange_line(bitmap,x+offset)
    assert min(abs(y-cut) for y,g in groups)>4
    return tuple((sum(g==name for y,g in groups),sum(g==name and y<cut for y,g in groups))
                 for name in ['treated','placebo'])


def run(pdf,out):
    assert hashlib.sha256(pdf.read_bytes()).hexdigest()==HASH,'Check deck/version'
    doc=fitz.open(pdf)
    assert len(doc)==32
    biopsy=chart(doc,13,(510,817))
    outcomes=chart(doc,15,(1017,797))
    lanes=[(13,'mAR',biopsy,301),(15,'walk',outcomes,231),(15,'SBMAFRS',outcomes,340),
           (15,'CK',outcomes,448),(15,'myoglobin',outcomes,553),(15,'QoL_PF',outcomes,661)]
    out.mkdir(exist_ok=True,parents=True)
    with (out/'bars.csv').open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['slide','measure','group','plotted','favorable_side','other_side'])
        for page,name,bitmap,x in lanes:
            readings={measure(bitmap,x,dx,sep) for dx in (-15,-7,0,7,15) for sep in (45,60,75)}
            assert len(readings)==1, (name,readings)
            counts=readings.pop()
            for arm,(n,favorable) in zip(('treated','placebo'),counts):
                w.writerow([page,name,arm,n,favorable,n-favorable])
            print(name,counts)


if __name__=='__main__':
    if not __debug__:raise ValueError('Keep assertions enabled')
    run(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).with_name('results'))
