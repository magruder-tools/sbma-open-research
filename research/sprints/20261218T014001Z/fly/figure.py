"""Create aggregate-only charts from the computed output folder."""
from pathlib import Path
import sys,csv
from html import escape
DARK='#162f40'; GREEN='#007566'; SHADE='#e1e9e9'; GRAY='#536773'; RED='#9e411e'
def render(src,dest):
    src,dest=Path(src),Path(dest)
    data=[]
    for t in ['Head','Thorax']:
        r,=[r for r in csv.DictReader((src/(t+'-split.csv')).open())if r['method']=='cpm'and r['top']=='200']
        for s in ['reuse','split']:
            a='reverse_'+s
            data.append((t,'Same Q112' if s=='reuse'else 'Held-out Q112',100*float(r[a]),100*float(r[a+'_median'])))
    parts=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1000 525" width="1000" height="525" role="img" aria-labelledby="title desc">',
       '<title id="title">A high percentage of reversed genes can arise under reassigned labels.</title>',
       '<desc id="desc">The median under permutation falls from 75 to 49 percent in heads and 82 to 48 percent in thorax on independent scoring libraries. Observed rates also fall, to 62 and 66 percent.</desc>',
       '<rect width="1000" height="525" fill="white"/>']
    def text(x,y,label,sz=17,c=DARK,b=400,anchor='start'):
        parts.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" fill="{c}" font-family="DejaVu Sans,sans-serif" font-size="{sz}" font-weight="{b}">{escape(str(label))}</text>')
    def line(x1,y1,x2,y2,c=SHADE,width=1):
        parts.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{c}" stroke-width="{width}"/>')
    def circle(x,y,c):
        parts.append(f'<circle cx="{x}" cy="{y}" r="7" fill="{c}"/>')
    text(34,34,'H09     /     GSE352020     •     FLY RNA',15,GREEN,700)
    text(34,80,'How often does a gene change in the opposite direction?',29,DARK,700)
    text(34,113,'Select 200 differences in three Q112 and three Q20 libraries. Compare SUMO-site mutants with Q112.',17,GRAY)
    circle(41,153,GREEN);text(60,159,'Observed',16,GREEN,700)
    circle(219,153,GRAY);text(238,159,'Median across 252 label assignments',16,GRAY,700)
    def x(p):return 313+6.19*p
    for v in range(0,101,20):
        line(x(v),188,x(v),419);text(x(v),443,str(v)+'%',15,GRAY,400,'middle')
    for i,(t,g,a,p)in enumerate(data):
        y=217+i*53+(i//2)*12
        if i%2==0:text(34,y+6,t,19,DARK,700)
        text(139,y+6,g,16,DARK,700 if i%2 else 400)
        line(x(p),y,x(a),y,'#9fbcba',4);circle(x(p),y,GRAY);circle(x(a),y,GREEN)
        text(x(p)-14,y+5,f'{p:.1f}%',16,GRAY,400,'end')
        text(x(a)+14,y+5,f'{a:.1f}%',16,GREEN,700)
    line(34,303,965,303)
    text(34,481,'Average over 100 overlapping splits in each tissue. Five libraries per genotype. Reassignment assumes exchangeability.',15,GRAY)
    text(34,505,'A change of sign alone does not measure distance to Q20, improved strength or longer survival.',15,GRAY)
    (dest/'opposition.svg').write_text('\n'.join(parts+['</svg>'])+'\n')
if __name__=='__main__':render(*sys.argv[1:])
