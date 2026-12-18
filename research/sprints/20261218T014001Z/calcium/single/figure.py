"""P62b,c. Draw participant-averaged estimates, no participant records."""
from pathlib import Path
import sys,pandas as pd
from xml.sax.saxutils import escape


def draw(folder,out):
    table=pd.read_csv(folder/'RNA_directions.csv')
    tab=table.query("threshold==.8 & minFibers==1 & block=='all' & method=='RNA_pool'")
    lines=['<svg xmlns="http://www.w3.org/2000/svg" width="1060" height="640" viewBox="0 0 1060 640">',
           '<title>The ATP2A1 and SLN to ATP2A1 ratio differences change sign with the reference fiber</title>',
           '<desc>Mean RNA differences within people. IIa-like fibers have higher SLN and ATP2A1 than I-like fibers. IIa-like fibers have higher SLN but lower ATP2A1 than IIx-like fibers.</desc>',
           '<rect width="1060" height="640" fill="white"/>',
           '<g font-family="DejaVu Sans,Arial,sans-serif">']
    ink='#122d43';muted='#49606d';dark='#096756';orange='#a14317'
    def label(x,y,s,size=17,c=ink,bold=False,anchor='start'):
        lines.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" font-weight="{700 if bold else 400}" fill="{c}">{escape(str(s))}</text>')
    def line(x,y,x2,y2,c,w=1):
        lines.append(f'<line x1="{x}" y1="{y}" x2="{x2}" y2="{y2}" stroke="{c}" stroke-width="{w}"/>')
    label(38,47,'SLN peaks in IIa-like fibers. ATP2A1 rises further in IIx-like fibers.',26,ink,True)
    label(38,82,'Mean paired log₂ RNA difference in human vastus lateralis, with 95% t intervals',19,muted)
    x=lambda v:236+(v+4)*71
    for k in range(-4,6):
        line(x(k),130,x(k),496,ink if k==0 else '#e2e8eb',1.5 if k==0 else 1)
        label(x(k),521,str(k).replace('-','−'),16,muted,False,'middle')
    for j,(name,arm,ref,sign,n) in enumerate([('I-like','MYH2','MYH7',1,14),('IIx-like','MYH1','MYH2',-1,11)]):
        y=140+j*198
        lines.append(f'<rect x="32" y="{y-26}" width="993" height="38" fill="#eef4f6"/>')
        label(44,y,'IIa-like compared with '+name+' fibers',18,ink,True)
        label(1013,y,f'{n} participants',17,muted,False,'end')
        for ix,g in enumerate(['SLN','ATP2A1','PLN','SLN/ATP2A1']):
            p=tab.query("gene==@g & arm==@arm & ref==@ref").iloc[0]
            val=sign*p['mean'];v1,v2=sorted([p.lo*sign,p.hi*sign])
            cy=y+39+ix*36
            color=dark if val>0 else orange
            label(43,cy+6,g,17,ink,True)
            line(x(v1),cy,x(v2),cy,color,4)
            for m in (v1,v2):line(x(m),cy-6,x(m),cy+6,color,2)
            lines.append(f'<circle cx="{x(val)}" cy="{cy}" r="6.5" fill="{color}"/>')
            label(1009,cy+6,f'{val:+.2f}'.replace('-','−'),18,color,True,'end')
    label(238,550,'Lower in IIa-like',15,orange,True)
    label(591,550,'Higher in IIa-like',15,dark,True)
    line(36,568,1022,568,'#c9d6de')
    label(38,593,'Individual fibers typed by RNA. Neither panel includes SBMA. Protein abundance may differ.',16,muted)
    label(38,619,'Reanalysis of Moreno-Justicia et al. (2025), Supplementary Datasets 3 and 28. P62b–c.',15,muted)
    out.write_text('\n'.join(lines+['</g></svg>'])+'\n')


if __name__=='__main__':draw(*map(Path,sys.argv[1:3]))
