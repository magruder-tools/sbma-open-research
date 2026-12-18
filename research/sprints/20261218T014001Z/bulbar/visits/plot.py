"""Original aggregate comparison diagram. Run after followup.py."""
from pathlib import Path
from html import escape
import csv
root=Path(__file__).resolve().parent
r={(int(x['month']),x['domain']):x for x in csv.DictReader((root/'results'/'mean_only.csv').open())}
navy='#142f47';ink='#152d42';slate='#455c6a';blue='#086783';orange='#ad491a';hair='#ccdade'
p=['<svg xmlns="http://www.w3.org/2000/svg" width="1140" height="700" viewBox="0 0 1140 700" role="img" aria-labelledby="title desc">',
   '<title id="title">Swallow grades by assessment group</title>',
   '<desc id="desc">At both visits, the group examined at baseline had a larger dutasteride minus placebo difference on repeated-swallow grades than the other participants. Displayed ranges cover rounding only.</desc>',
   '<rect width="1140" height="700" fill="#ffffff"/>']
def txt(x,y,v,n=19,w=400,c=ink,anchor='start'):
    p.append(f'<text x="{x}" y="{y}" fill="{c}" text-anchor="{anchor}" font-family="DejaVu Sans, sans-serif" font-size="{n}" font-weight="{w}">{escape(v)}</text>')
def line(x,y,u,v,c,width=1):
    p.append(f'<path d="M{x:.2f} {y} L{u:.2f} {v}" stroke="{c}" stroke-width="{width}" stroke-linecap="round"/>')
def point(x,y,g):
    if g=='initial':p.append(f'<circle cx="{x:.2f}" cy="{y}" r="8" fill="{blue}"/>')
    else:p.append(f'<path fill="{orange}" d="M{x:.2f} {y-10}l10 10 -10 10 -10 -10Z"/>')
txt(42,42,'W15d    /    NIH DUTASTERIDE TRIAL    /    OBSERVED VISIT SCORES',15,700,blue)
txt(42,91,'The larger gap appears in the group tested at entry',34,700,navy)
txt(42,128,'Dutasteride minus placebo, in grades averaged across three textures',22,400,slate)
point(50,177,'initial');txt(70,184,'Tested at baseline for bulbar complaints',18,700,blue)
point(545,177,'other');txt(565,184,'Other examinations at that visit',18,700,orange)
line(40,207,1100,207,hair)
def x(v):return 525+510*v
for k in [-.4,-.2,0,.2,.4,.6,.8,1]:
    line(x(k),236,x(k),552,slate if k==0 else '#d9e4e7',2 if k==0 else 1)
    txt(x(k),580,'0' if k==0 else f'{k:+.1f}'.replace('-','−'),16,400,slate,'middle')
for j,month in enumerate([12,24]):
    y=241+j*165
    txt(42,y,'Month '+str(month),20,700,ink)
    for i,d in enumerate(['repeat','pool']):
        row=r[month,d]
        Y=y+36+i*68
        txt(42,Y+6,'Repeated swallows' if i==0 else 'Vallecular pooling',19,400,slate)
        for g,dy,c in [('initial',-14,blue),('other',14,orange)]:
            z=Y+dy
            fl=lambda a:float(row[g+a])
            line(x(fl('_lo')),z,x(fl('_hi')),z,c,4)
            point(x(fl('')),z,g)
            txt(x(fl('_hi'))+14,z+6,f"{fl(''):+.2f}".replace('-','−'),17,700,c)
    if j==0:line(42,376,1100,376,hair)
line(40,602,1100,602,hair)
txt(42,633,'Bars cover rounding only. Sampling error is larger. The direction of clinical improvement is unclear.',17,700,ink)
txt(42,663,'Source  Fernández-Rhodes et al., Lancet Neurology (2011), Webappendix Table 6, pp. 15–16. AI-assisted reanalysis.',16,400,slate)
p.append('</svg>')
(root/'contrast.svg').write_text('\n'.join(p)+'\n')
