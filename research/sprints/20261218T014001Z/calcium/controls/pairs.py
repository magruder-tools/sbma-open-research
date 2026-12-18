"""P63l. Plots differences of log-scale means for two comparisons."""
from pathlib import Path
import pandas as pd
import sys
from xml.sax.saxutils import escape


def draw(path):
    v=pd.read_csv(path/'markers.csv')
    a=v[(v.type=='released')&(v.offset==.5)].set_index(['contrast','gene'])
    g=['Uchl1','Scn5a','Ankrd1','Chrng','Eda2r','Sln','Atp2a2','Myh7','Tnnc1','Tnni1']
    c='#103653';amber='#a74817';teal='#00776a';muted='#466476'
    svg=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1120 696" width="1120" height="696">',
         '<title>Uchl1 RNA and slow muscle markers differ in opposite directions</title>',
         '<desc>On the intact side, between-strain differences in Uchl1 are small. On the injured side C57BL/6 expression is much higher. Slow muscle markers are higher in BALB/c on both sides. Three libraries per group, with no identified causal source.</desc>',
         '<rect width="1120" height="696" fill="white"/>','<g font-family="DejaVu Sans,Arial,sans-serif">']
    def label(x,y,t,n=17,f=c,wt=400,anchor='start'):
        svg.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" fill="{f}" font-size="{n}" font-weight="{wt}">{escape(t)}</text>')
    def line(x,y,u,v,color,width=1):
        svg.append(f'<line x1="{x}" x2="{u}" y1="{y}" y2="{v}" stroke="{color}" stroke-width="{width}"/>')
    label(40,45,'The Uchl1 difference appears on the denervated side',31,c,700)
    label(40,79,'C57BL/6 minus BALB/c in mouse gastrocnemius, two weeks after unilateral nerve injury',20,muted)
    label(40,117,'GSE253469     /     3 libraries per strain and side     /     log₂ of deposited RNA abundance + 0.5',16,muted)
    x=lambda k:628+60*k
    label(208,168,'Higher in BALB/c',16,c,700)
    label(928,168,'Higher in C57BL/6',16,c,700,'end')
    label(1018,168,'Difference',16,c,700,'middle')
    for i in range(-7,6):
        line(x(i),180,x(i),600,c if i==0 else '#dce6eb',1.6 if i==0 else 1)
        label(x(i),624,str(i).replace('-','−'),15,muted,400,'middle')
    for i,gene in enumerate(g):
        y=202+42*i
        label(42,y+6,gene,18,c,700 if i==0 else 500)
        p,q=[-a.loc[(arm,gene),'delta'] for arm in ['left_BvsC','right_BvsC']]
        line(x(p),y,x(q),y,'#a3b8c4',3)
        for j,val in enumerate([p,q]):
            color=[teal,amber][j]
            if j:svg.append(f'<circle cx="{x(val)}" cy="{y}" r="6.9" fill="{color}"/>')
            else:svg.append(f'<rect x="{x(val)-6}" y="{y-6}" width="12" height="12" fill="{color}"/>')
            label(985+69*j,y+6,f'{val:+.2f}'.replace('-','−'),16,color,600,'middle')
    label(40,663,'■  Intact side',18,teal,700)
    label(215,663,'●  Denervated side',18,amber,700)
    label(465,663,'The data cannot separate genetic and technical effects.',16,muted)
    svg.append('</g></svg>')
    return '\n'.join(svg)+'\n'


if __name__=='__main__':
    Path(sys.argv[2]).write_text(draw(Path(sys.argv[1])))
