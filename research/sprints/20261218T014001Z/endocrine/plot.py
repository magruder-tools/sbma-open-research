"""Original descriptive chart with design intervals and separate benchmark data."""
import csv
from html import escape
from pathlib import Path
r=Path(__file__).resolve().parent
data={(z['group'],z['stat']):z for z in csv.DictReader((r/'results'/'primary.csv').open())}
navy='#102d44';teal='#006965';red='#a14113';muted='#49616e';hair='#d1e0e3';paper='#ffffff'
out=['<svg xmlns="http://www.w3.org/2000/svg" width="1140" height="745" viewBox="0 0 1140 745" role="img" aria-labelledby="title desc">',
     '<title id="title">The same hormone threshold flags more older men</title>',
     '<desc id="desc">Across five NHANES age bands, estimated percentages with the product of LH and testosterone above 138 were 13.6, 11.5, 16.9, 23.8, and 34.0 percent. The overall age-calibrated percentage was 19.7.</desc>',
     '<rect width="1140" height="745" fill="white"/>']
def txt(x,y,t,size=19,color=muted,weight=400,align='start'):
    out.append(f'<text x="{x}" y="{y}" fill="{color}" text-anchor="{align}" font-family="DejaVu Sans,sans-serif" font-size="{size}" font-weight="{weight}">{escape(t)}</text>')
def line(x,y,a,b,c=hair,w=1):
    out.append(f'<path d="M{x:.2f} {y:.2f} L{a:.2f} {b:.2f}" stroke="{c}" stroke-width="{w}" stroke-linecap="round"/>')
def absc(v):return 300+1300*v
txt(42,43,'H01   /   US NATIONAL HEALTH AND NUTRITION EXAMINATION SURVEY   /   2021–23',15,teal,700)
txt(42,94,'The same hormone cutoff flags more older men',36,navy,700)
txt(42,133,'Share with luteinizing hormone × total testosterone above 138 IU·nmol/L²',22)
for i in range(6):
    x=absc(i/10);line(x,194,x,591);txt(x,180,str(i*10)+'%',17,muted,400,'middle')
txt(42,180,'Age, years',17,muted,700)
txt(1088,180,'Estimate',17,muted,700,'end')
for i,(k,label) in enumerate([('30s','30–39'),('40s','40–49'),('50s','50–59'),('60s','60–69'),('70s','70–79'),('Italy_age','Reweighted')]):
    y=227+62*i+(28 if i==5 else 0)
    v=data[k,'above_138']
    point,lo,hi=[float(v[n]) for n in ['mean','lo','hi']]
    color=teal if i<5 else red
    if i==5:line(42,y-48,1090,y-48)
    txt(42,y+7,label,21,navy,700)
    txt(275,y+6,'n = '+format(int(v['n']),','),16,muted,400,'end')
    line(absc(lo),y,absc(hi),y,color,4)
    for x in [absc(lo),absc(hi)]:line(x,y-7,x,y+7,color,2)
    out.append(f'<circle cx="{absc(point):.2f}" cy="{y}" r="9" fill="{color}" stroke="white" stroke-width="1.5"/>')
    txt(1088,y+8,f'{100*point:.1f}%',23,color,700,'end')
line(42,611,1090,611)
txt(42,644,'Bars show 95% survey intervals. This analysis uses no SBMA status for survey participants.',20,navy,700)
txt(42,675,'The last row weights men 27–78 to the age mean and SD in Querin et al. (2016). It reuses survey data.',17)
txt(42,710,'Source   CDC NHANES TST_L and DEMO_L, August 2021–August 2023. AI-assisted analysis.',16)
out.append('</svg>')
(r/'age.svg').write_text('\n'.join(out)+'\n')
