"""Paired display of survey contrast estimates, with model-based free T separate."""
import csv
from pathlib import Path
from html import escape
root=Path(__file__).resolve().parent
with open(root/'replication.csv') as f:rows=list(csv.DictReader(f))
ink='#142f40';dim='#425d6a'
out=['<svg xmlns="http://www.w3.org/2000/svg" width="1040" height="465" viewBox="0 0 1040 465" role="img">',
     '<title>Change in survey testosterone after matching SHBG as well as age</title>',
     '<rect width="1040" height="465" fill="#fbfcfa"/>']
def label(x,y,s,size=17,clr=ink,weight=400,anchor='start'):
    out.append(f'<text x="{x}" y="{y}" fill="{clr}" font-size="{size}" font-weight="{weight}" text-anchor="{anchor}" font-family="Arial, sans-serif">{escape(s)}</text>')
def line(x,y,x2,y2,clr,w=1):
    out.append(f'<line x1="{x}" y1="{y}" x2="{x2}" y2="{y2}" stroke="{clr}" stroke-width="{w}"/>')
label(27,39,'What changes when the reference group has higher SHBG?',28,ink,700)
label(27,70,'Estimated change in the US survey mean after adding the German binding-protein targets to age matching',17,dim)
line(27,94,1012,94,'#afc4bf')
for j,(key,tit,mult,x0,lo,hi,step,clr) in enumerate([
    ('Tnm','Total testosterone  ·  nmol/L',1,217,-1,6,1,'#08665e'),
    ('fixed','Calculated free testosterone  ·  pmol/L',1000,644,-15,20,5,'#61428b')]):
    label(x0,128,tit,18,ink,700)
    def X(v):return x0+334*(v-lo)/(hi-lo)
    for t in range(lo,hi+1,step):
        line(X(t),165,X(t),355,'#729198' if t==0 else '#dee6e3',2 if t==0 else 1)
        label(X(t),377,str(t).replace('-','−'),15,dim,400,'middle')
    for i,(p,name) in enumerate(zip('HIL',['2013–2014','2015–2016','2021–2023'])):
        r=next(a for a in rows if a['period']==p and a['measure']==key and a['group']=='all')
        b,l,h=[mult*float(r[k])for k in ['change','lo','hi']]
        y=190+69*i
        if not j:
            label(27,y,name,18,ink,700)
            label(27,y+21,'n = '+format(int(r['n']),','),15,dim)
        line(X(l),y,X(h),y,clr,3)
        for val in (l,h):line(X(val),y-6,X(val),y+6,clr,2)
        out.append(f'<circle cx="{X(b)}" cy="{y}" r="7" fill="{clr}"/>')
        out.append(f'<rect x="{X(b)-25}" y="{y-31}" width="50" height="20" fill="#fbfcfa"/>')
        label(X(b),y-14,f'{b:+.2f}' if not j else f'{b:+.1f}',16,clr,700,'middle')
line(27,396,1012,396,'#afc4bf')
label(27,422,'Dots show changes in weighted means. Lines show 95% survey intervals with the clinical targets held fixed.',16,dim)
label(27,446,'NHANES men aged 27–78  ·  Calculated free testosterone assumes albumin 43 g/L  ·  H03e',15,dim)
out.append('</svg>')
(root/'change.svg').write_text('\n'.join(out)+'\n')
