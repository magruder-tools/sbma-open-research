"""Original data visualization of GSE297069 reanalysis. No source image is reused."""
from pathlib import Path
import csv,sys
from collections import Counter
from html import escape

def make(folder):
    data=[]
    with (folder/'contrasts.csv').open() as f:
        for r in csv.DictReader(f):
            x,y=[abs(float(r[k])/float(r['vehicle_gap'])) for k in ['case_vs_unexposed','case_vs_exposed']]
            assert 0<=x<=2.2 and 0<=y<=1.8
            data.append((r['gene'],x,y))
    ink='#142f41';grey='#455f70';grid='#d7e1e4';blue='#265d83'
    green='#08786a';orange='#b35423';purple='#715689'
    svg=['<svg xmlns="http://www.w3.org/2000/svg" width="1100" height="665" viewBox="0 0 1100 665" role="img" aria-labelledby="title desc">',
         '<title id="title">How much of the gene expression gap remains?</title>',
         '<desc id="desc">On treating affected cultures, 62 of 72 genes halve the gap to untreated control cells. Comparing both treated groups gives 35. The two definitions agree on 32 positives and 7 negatives.</desc>',
         '<rect width="1100" height="665" fill="#ffffff"/>','<g font-family="sans-serif">']
    def text(x,y,s,size=16,fill=ink,weight=400,anchor='start',extra=''):
        svg.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{fill}" font-weight="{weight}" text-anchor="{anchor}" {extra}>{escape(s)}</text>')
    def line(x,y,u,v,color=grid,width=1,dash=''):
        d=f' stroke-dasharray="{dash}"' if dash else ''
        svg.append(f'<path d="M{x:.2f} {y:.2f} L{u:.2f} {v:.2f}" stroke="{color}" stroke-width="{width}"{d} fill="none"/>')
    def xy(x,y):return 104+x*264,548-y*238
    text(42,47,'A change of control shifts the apparent recovery',29,ink,700)
    text(43,79,'Share of the original absolute log₂ gap remaining after treating the SBMA lines',18,grey)
    for n in [0,.25,.5,.75,1,1.25,1.5,1.75,2]:
        a,b=xy(n,n)
        heavy=n==.5
        line(a,119.6,a,548,grey if heavy else grid,1.7 if heavy else 1,'6 4' if heavy else '')
        if n<=1.75:line(104,b,684.8,b,grey if heavy else grid,1.7 if heavy else 1,'6 4' if heavy else '')
        if (n*2)%1==0:
            text(a,572,f'{n:.0%}',14,grey,700 if heavy else 400,'middle')
            if n<=1.75:text(93,b+5,f'{n:.0%}',14,grey,700 if heavy else 400,'end')
    text(395,603,'Gap to control lines on vehicle',17,ink,600,'middle')
    text(0,0,'Gap to control lines on drug',17,ink,600,'middle','transform="translate(32 334) rotate(-90)"')
    group={(True,True):(green,'Both comparisons'),(True,False):(orange,'Vehicle controls only'),
           (False,True):(purple,'Treated controls only'),(False,False):(blue,'Neither')}
    counts=Counter()
    for name,x,y in data:
        p,q=xy(x,y)
        k=(x<=.5,y<=.5)
        counts[k]+=1
        c=group[k][0]
        svg.append(f'<circle cx="{p:.2f}" cy="{q:.2f}" r="6.3" fill="{c}" fill-opacity="0.83" stroke="#fff" stroke-width="1.4"><title>{escape(name)} · {x:.1%} / {y:.1%}</title></circle>')
    for gene,dx,dy in [('C1QTNF2',44,-31),('PCDH1',-12,-40),('LINC02593',-142,-14),('HAND1',50,-5)]:
        _,x,y=next(d for d in data if d[0]==gene)
        a,b=xy(x,y)
        u,v=a+dx,b+dy
        line(a,b,u+(6 if dx<0 else -6),v+5 if dy<0 else v,ink,1)
        text(u,v,gene,14,ink,700)
    line(712,122,712,548)
    text(745,151,'Halved the original gap',20,ink,700)
    for j,(k,(c,label)) in enumerate(group.items()):
        y=197+j*45
        svg.append(f'<circle cx="754" cy="{y-6}" r="7" fill="{c}"/>')
        text(775,y,label,16,ink)
        text(1041,y,str(counts[k]),19,c,700,'end')
    line(747,360,1041,360)
    for n,ln in enumerate(['A point is one selected gene.','The dark lines mark 50%.','A smaller value means the','two groups are closer together.','','The gap can shrink because','control cells also change.']):
        text(747,397+n*24,ln,16,grey)
    line(42,622,1053,622)
    text(43,648,'GSE297069  /  2 affected and 2 control cell lines  /  72 selected RNAs  /  Median-ratio analysis, 0.5 offset',14,grey)
    svg+=['</g>','</svg>']
    (folder/'gap.svg').write_text('\n'.join(svg)+'\n')
if __name__=='__main__':make(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('results'))
