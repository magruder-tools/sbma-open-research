"""P65b,c,f. Descriptive percentages. Different protocols. Generate SVG from group tables."""
import math,csv,sys
from pathlib import Path
from html import escape
folder=Path(sys.argv[1])
a=list(csv.DictReader((folder/'shares.csv').open()))
b=list(csv.DictReader((folder/'injury.csv').open()))
doc=['<svg xmlns="http://www.w3.org/2000/svg" width="1060" height="870" viewBox="0 0 1060 870" role="img" aria-labelledby="title desc">',
     '<title id="title">Atp2a1 exon 22 skipping in three independent mouse muscle series</title>',
     '<desc id="desc">High at four days of age, low in adult controls, increasing after nerve injury, and lower with two HDAC interventions after injury.</desc>',
     '<rect width="1060" height="870" fill="white"/>']
navy='#153147';teal='#006c65';red='#ac4728';dim='#476074'
def txt(x,y,s,f=17,c=navy,bold=False,anchor='start'):
    doc.append(f'<text x="{x}" y="{y}" fill="{c}" font-size="{f}" font-weight="{700 if bold else 400}" font-family="DejaVu Sans, sans-serif" text-anchor="{anchor}">{escape(s)}</text>')
def line(x,y,z,t,c='#d3dce3',w=1):
    doc.append(f'<line x1="{x:.1f}" y1="{y:.1f}" x2="{z:.1f}" y2="{t:.1f}" stroke="{c}" stroke-width="{w}"/>')
def spot(x,y,c,r=6):
    doc.append(f'<circle cx="{x:.1f}" cy="{y}" r="{r}" fill="{c}"/>')
def x(p):return 300+138*(math.log10(p)+2)
def fmt(p):return f'{p:.3f}' if p<1 else f'{p:.2f}'
txt(35,42,'A developmental splice form returns after nerve injury',29,navy,True)
txt(36,74,'Atp2a1 exon 22 skipping in mouse gastrocnemius  •  Percent shown on a log scale',19,dim)
for v in [.01,.1,1,10,100]:
    txt(round(x(v)),111,f'{v:g}%',15,dim,True,'middle')
    for a1,a2 in [(162,351),(421,611),(675,782)]:line(x(v),a1,x(v),a2)
txt(36,147,'Age',19,teal,True)
txt(95,147,'Long reads, pooled within age, four libraries per group',16,dim)
txt(1012,147,'Skip  %',16,teal,True,'end')
y=176
for z in a:
    if z['sex']!='both' or z['ratio']!='1b':continue
    p=float(z['pooled'])
    u=z['age'].replace(' day',' days').replace(' month',' months').replace('-','–')
    txt(36,y+5,u);spot(x(p),y,teal);txt(1012,y+5,fmt(p),17,teal,True,'end')
    y+=27
line(36,365,1020,365)
txt(36,399,'Time after surgery',19,navy,True)
txt(258,399,'Short reads, four pairs per day',16,dim)
spot(570,393,navy);txt(587,399,'Other leg',16,navy)
spot(701,393,red);txt(717,399,'Denervated',16,red)
def row(k):
    z,=[r for r in b if r['window']=='exact' and r['inclusion']=='mean' and r['group']==k]
    return float(z['mean'])
y=435
for d in [0,1,3,7,14,30,90]:
    u,v=row('CTL_'+str(d)),row('DN_'+str(d))
    txt(36,y+5,'Day '+str(d))
    line(x(u),y-2,x(v),y+2,'#a6bac8',3);spot(x(u),y-2,navy,5);spot(x(v),y+2,red,5)
    txt(940,y+5,fmt(u),17,navy,False,'end');txt(1012,y+5,fmt(v),17,red,True,'end')
    y+=27
line(36,623,1020,623)
txt(36,656,'Two weeks after surgery',19,navy,True)
txt(324,656,'Separate study, short reads, means of 7–10 libraries',16,dim)
y=691
for name,arm,c in [('Intact, vehicle','WT_VEH_CON',navy),('Cut, vehicle','WT_VEH_DEN',red),('Cut, NVS-HD1','WT_NVS-HD1_DEN',teal),('Cut, Hdac4 knockout','iRKO_VEH_DEN',teal)]:
    u=row(arm)
    txt(36,y+5,name);spot(x(u),y,c);txt(1012,y+5,fmt(u),17,c,True,'end');y+=27
line(36,800,1020,800)
txt(36,829,'Compare within each study. Denominators differ between protocols. RNA does not establish protein abundance.',16,dim)
txt(36,853,'P65b,c,f    •    GEO / ENCODE mouse atlas, SRP196460 and SRP219834    •    Preliminary',15,dim)
Path(sys.argv[2]).write_text('\n'.join(doc+['</svg>','']))
