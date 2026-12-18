"""P65j. Relative exon signal and 90-day local coverage. No individual profiles."""
import csv,sys
from pathlib import Path
from html import escape
d=Path(sys.argv[1])
def data(name):return list(csv.DictReader((d/(name+'.csv')).open()))
doc=['<svg xmlns="http://www.w3.org/2000/svg" width="1060" height="725" viewBox="0 0 1060 725" role="img" aria-labelledby="title desc">',
     '<title id="title">Time changes the interpretation of a negative surgical control</title>',
     '<desc id="desc">Local Clcn1 exon 7a signal relative to adjacent exons was similar at 72 hours but higher by day 90. A separate study disagrees at day 14.</desc>',
     '<rect width="1060" height="725" fill="white"/>']
navy='#122f45';teal='#006d68';red='#a63d21';dim='#425c71';grid='#d4dee5'
def txt(x,y,s,f=17,c=navy,bold=False,anchor='start'):
    doc.append(f'<text x="{x:.2f}" y="{y:.2f}" fill="{c}" font-size="{f}" font-weight="{700 if bold else 400}" font-family="DejaVu Sans, sans-serif" text-anchor="{anchor}">{escape(s)}</text>')
def line(x,y,z,t,c=grid,w=1):
    doc.append(f'<line x1="{x:.1f}" y1="{y:.1f}" x2="{z:.1f}" y2="{t:.1f}" stroke="{c}" stroke-width="{w}"/>')
def spot(x,y,c,r=6):
    doc.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{c}"/>')
txt(38,46,'An early surgical control can miss a late RNA change',29,navy,True)
txt(38,81,'Mouse gastrocnemius   •   Clcn1 exon 7a coverage relative to the two neighboring exons',18,dim)
txt(38,129,'After subtracting local background',20,navy,True)
txt(38,156,'Group means after tibial nerve transection',16,dim)
txt(574,129,'The day 90 signal has sharp edges',20,navy,True)
txt(574,156,'Coverage before subtracting local background',16,dim)
for xx in (55,595):
    for i,c,name in [(0,teal,'Other leg'),(1,red,'Denervated')]:
        spot(xx+174*i,190,c)
        txt(xx+16+174*i,196,name,17,c,True)
v={r['group']:float(r['mean']) for r in data('neighbors') if r['measure']=='relative79'}
x=lambda z:96+z*15.6
for k in [0,5,10,15,20,25]:
    line(x(k),218,x(k),481)
    txt(x(k),508,str(k),16,dim,False,'middle')
for i,k in enumerate([0,1,3,7,14,30,90]):
    y=236+i*38
    u,w=v['CTL_'+str(k)],v['DN_'+str(k)]
    txt(38,y+5,str(k)+' d',17,navy,k in (3,90))
    line(x(u),y-3,x(w),y+3,'#9cabb6',3)
    spot(x(u),y-3,teal);spot(x(w),y+3,red)
txt(291,544,'Local excess per 100 units of adjacent coverage',16,dim,False,'middle')
z=lambda i:622+386*(i+150)/378
y=lambda t:481-6.4*t
doc.append(f'<rect x="{z(0):.2f}" y="218" width="{z(79)-z(0):.2f}" height="263" fill="#f8eddb"/>')
for k in [0,10,20,30,40]:
    line(622,y(k),1008,y(k))
    txt(607,y(k)+6,str(k),16,dim,False,'end')
for i in [-100,0,79,180]:
    txt(z(i),508,str(i),16,dim,False,'middle')
for g,c in [('DN_90',red),('CTL_90',teal)]:
    pts=[]
    for r in data('profile'):
        if r['group']!=g:continue
        off=(int(r['offsetStart'])+int(r['offsetEnd']))/2
        if -150<=off<=228:
            pts.append(f"{z(off):.1f},{y(float(r['mean'])):.1f}")
    doc.append(f'<polyline stroke="{c}" stroke-width="3" points="{" ".join(pts)}" fill="none"/>')
txt(817,544,'Bases from exon start, in nine-base bins',16,dim,False,'middle')
txt(999,248,'Exon 7a',16,navy,True,'end')
line(z(79),242,915,242,dim)
line(38,569,1012,569)
txt(38,601,'The two-week comparison conflicts across studies.',19,navy,True)
txt(38,634,'With a different surgery and RNA preparation, the local excess was 4.77 after injury vs 5.59 in controls.',17,navy)
txt(38,661,'Four pairs per time point in the main study. The ratio can rise when other parts of the transcript fall.',17,dim)
txt(38,699,'P65h,j,k    •    SRP196460 and SRP219834     •    Descriptive RNA coverage, not percent spliced in',16,dim)
Path(sys.argv[2]).write_text('\n'.join(doc+['</svg>','']))
