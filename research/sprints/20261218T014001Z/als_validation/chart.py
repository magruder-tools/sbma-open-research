"""P52. Draw the exposed Testing-set comparison from aggregate tables."""
from pathlib import Path
from html import escape
import sys
import csv
d=Path(sys.argv[1])
def fetch(f):
    with (d/f).open() as w:
        return [r for r in csv.DictReader(w) if r["set"]=="Testing"]
p={r['match']:r for r in fetch("increment.csv") if r['model']=='rf_panel17_clinical'}
q={r['match']:r for r in fetch("fair.csv") if r['base']=='rf_nefl' and r['model']=='rf_all'}
wins=lambda r: round(2*float(r['diff'])*float(r['pairs']))/2
total= wins(p['pooled'])
cross= wins(p['cross_tube'])
same= wins(p['tube'])
assert total==cross+same and total==329.5 and cross==312.5
g=['<svg xmlns="http://www.w3.org/2000/svg" width="1060" height="652" viewBox="0 0 1060 652" role="img" aria-labelledby="title desc">',
'<title id="title">How collection tube changes the comparison with NEFL</title>',
'<desc id="desc">In the Testing cohort most extra pair wins come from cross-tube comparisons. The AUC gain shrinks to 0.005 for equally adjusted forests. Intervals show substantial uncertainty.</desc>']
ink='#142D3A'
green='#006760'
blue='#27659C'
rust='#A74B1D'
grey='#455B69'
def rect(x,y,w,h,c):
    g.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{c}"/>')
def line(x,y,b,t,c,r):
    g.append(f'<line x1="{x}" y1="{y}" x2="{b}" y2="{t}" stroke="{c}" stroke-width="{r}"/>')
def txt(x,y,s,n=16,col=ink,w=400,anchor="start"):
    g.append(f'<text x="{x}" y="{y}" font-size="{n}" font-family="DejaVu Sans,Arial,sans-serif" fill="{col}" font-weight="{w}" text-anchor="{anchor}">{escape(str(s))}</text>')
rect(0,0,1060,652,'#FCFCFA')
txt(36,34,"SBMA OPEN RESEARCH     /     P52c–d     /     EXPLORATORY ALS REANALYSIS",14,green,700)
txt(36,78,"Which case–control pairs account for the gain?",32,ink,700)
txt(36,109,"The 17-protein forest gains 329.5 net pair wins over raw NEFL in the 122-person Testing set.",19,grey)
width=988*cross/total
rect(36,135,width,18,green)
rect(36+width,135,988-width,18,rust)
txt(36,181,f"Different tubes     {cross:g} wins  ({100*cross/total:.1f}%)",18,green,700)
txt(1024,181,f"Same tube     {same:g} wins",18,rust,700,'end')
line(36,206,1024,206,'#D0DADD',1)
txt(36,238,"Change in AUC",20,ink,700)
txt(263,238,"Pairs",16,ink,700,"end")
txt(835,238,"Difference  [95% interval]",15,ink,700,"middle")
x=lambda v: 305+410*(v+.07)/.33
for s in [-.05,0,.05,.1,.15,.2,.25]:
    line(x(s),261,x(s),520,'#617985' if s==0 else '#DFE6E8',1.5 if s==0 else 1)
    txt(x(s),544,'0' if s==0 else f'{s:+.2f}'.replace('-','−'),13,grey,400,'middle')
def fmt(a):return f'{a:+.3f}'.replace('-','−')
for j,(lbl,v,key,c) in enumerate([('All vs raw NEFL',p,'pooled',ink),
       ('Different tubes',p,'cross_tube',green),('Same tube',p,'tube',rust),
       ('Same tube and sex',p,'sex_tube',rust),
       ('Matched inputs¹',q,'pooled',blue)]):
    r=v[key]
    pt,lo,hi=(float(r[h]) for h in ['diff','pctlo','pcthi'])
    y=285+j*51
    txt(36,y+6,lbl,17,c,700 if j in (0,4) else 400)
    txt(263,y+6,f"{int(r['pairs']):,}",16,ink,400,'end')
    line(x(lo),y,x(hi),y,c,3)
    line(x(lo),y-5,x(lo),y+5,c,2)
    line(x(hi),y-5,x(hi),y+5,c,2)
    g.append(f'<circle cx="{x(pt)}" cy="{y}" r="6.5" fill="{c}" stroke="white" stroke-width="1"/>')
    txt(1024,y+6,f"{fmt(pt)}   [{fmt(lo)}, {fmt(hi)}]",17,c,700 if j in (0,4)else 400,'end')
txt(36,582,"¹ Both forests receive age, sex and tube. Compare 17 proteins with NEFL alone, using all pairs.",16,blue)
txt(36,610,"Intervals resample people within diagnosis and hold the trained models fixed. Ties earn half a win.",15,grey)
txt(36,634,"Chia et al.  •  Zenodo 18894683  •  Fixed feature analysis  •  AI-assisted  •  18 Dec 2026",14,grey)
g.append('</svg>')
(d/'pairs.svg').write_text('\n'.join(g)+'\n')
