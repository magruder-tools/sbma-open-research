"""Aggregate contrast comparison. Run with the same arguments as ranking.py."""
from ranking import *
from xml.sax.saxutils import escape


def draw(a):
    bg='#ffffff'
    ink='#172f42'
    light='#ced8e0'
    quiet='#455f71'
    blue='#185e93'
    brown='#ae4221'
    S=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1160 784" width="1160" height="784">',
        '<title>The NIH and UCL contrasts separate more for hemolysis-sensitive assays</title>',
        '<desc>Each point is a protein. Ninety-one of a hundred with largest induced increases and thirty-five of a hundred with effects closest to zero have higher levels in NIH cases and lower levels in UCL cases.</desc>',
        '<rect width="1160" height="784" fill="white"/>']
    def text(x,y,t,size,fill=ink,w=400,align='start',extra=''):
        S.append(f'<text x="{x}" y="{y}" font-family="DejaVu Sans, sans-serif" fill="{fill}" font-weight="{w}" font-size="{size}" text-anchor="{align}" {extra}>{escape(t)}</text>')
    def line(x,y,xx,yy,color=light,w=1,d=''):
        S.append(f'<line x1="{x:.2f}" y1="{y:.2f}" x2="{xx:.2f}" y2="{yy:.2f}" stroke="{color}" stroke-width="{w}" {d}/>')
    text(57,39,'SBMA   /   DETECTION AND HANDLING                                          R14    ·    EXPLORATORY',15,quiet,700)
    text(55,86,'Case–control differences point in opposite directions',34,ink,700)
    text(56,122,'Each dot is a protein. The two sets come from an independent hemolysis experiment.',21,quiet)
    text(26,425,'UCL log₂ case–control difference',18,ink,500,'middle','transform="rotate(-90 26 425)"')
    t=a.dropna(subset=['hem'])
    g=t.nlargest(100,'hem')
    h=t.loc[t.hem.abs().nsmallest(100).index]
    for d,left,color,label in [(g,91,brown,'Largest induced increases'),(h,646,blue,'Induced effects closest to zero')]:
        top=200
        size=434
        X=lambda v:left+size*(v+2.12)/5.24
        Y=lambda v:top+size*(3.12-v)/5.24
        text(left,174,label,21,ink,700)
        S.append(f'<rect x="{X(0)}" y="{Y(0)}" width="{X(3.12)-X(0)}" height="{Y(-2.12)-Y(0)}" fill="#e7f3ee"/>')
        for v in [-2,-1,0,1,2,3]:
            c=light if v else quiet
            line(left,Y(v),left+size,Y(v),c,1 if v else 1.6)
            line(X(v),top,X(v),top+size,c,1 if v else 1.6)
            text(round(X(v)),659,str(v).replace('-','−'),16,quiet,400,'middle')
            text(left-13,round(Y(v)+5),str(v).replace('-','−'),16,quiet,400,'end')
        line(left,top+size,left+size,top+size)
        line(left,top,left,top+size)
        for _,r in d.iterrows():
            xx=X(r.ndelta)
            yy=Y(r.udelta)
            assert left<xx<left+size and top<yy<top+size
            S.append(f'<circle cx="{xx:.2f}" cy="{yy:.2f}" r="4.1" fill="{color}" fill-opacity=".72" stroke="white" stroke-width=".6"/>')
            if r['name']=='CA3':
                text(round(xx-11),round(yy+5),'CA3',16,color,700,'end')
            if r['name']=='MSTN':
                text(round(xx),round(yy+24),'MSTN',15,color,600,'middle')
        count=sum((d.ndelta>0)&(d.udelta<0))
        text(left+9,239,f'{count}/100',28,color,700)
        text(left+9,265,'in green area',16,quiet)
    text(585,697,'NIH log₂ case–control difference',19,ink,500,'middle')
    text(58,735,'Green marks higher levels in NIH cases and lower levels in UCL cases. The dots share donors.',17,quiet)
    text(58,762,'Tebbenkamp et al. Fig2 B.D+Fig3   ·   Candia et al. Data 6   ·   AI-assisted analysis, December 2026',15,quiet)
    S.append('</svg>')
    (HERE/'contrasts.svg').write_text('\n'.join(S)+'\n')


if __name__=='__main__':draw(get(*sys.argv[1:6]))
