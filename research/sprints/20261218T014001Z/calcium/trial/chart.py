"""P63a,e. Original comparison of two derived summaries. SVG only."""
from trajectory import *
from xml.sax.saxutils import escape


def draw(out):
    w=1170;h=682
    c=['#16334a','#00675a','#a34611']
    gray='#435f70'
    q=['<svg xmlns="http://www.w3.org/2000/svg" width="1170" height="682" viewBox="0 0 1170 682">',
       '<title>Different grip trajectories accompany shifts in the same direction for fiber size.</title>',
       '<desc>Two SBMA mouse treatment groups have larger shares of fibers above 1200 through 2400 square micrometers than vehicle. Only the SERCA activator shows consistently higher normalized grip at weeks 22 through 25. Readings approximate.</desc>',
       '<rect width="1170" height="682" fill="white"/>','<g font-family="DejaVu Sans,Arial,sans-serif">']
    def text(x,y,s,n=17,color=c[0],anchor='start',weight=400):
        q.append(f'<text x="{x}" y="{y}" font-size="{n}" font-weight="{weight}" text-anchor="{anchor}" fill="{color}">{escape(str(s))}</text>')
    def line(x,y,a,b,color,width=1,extra=''):
        q.append(f'<line x1="{x}" y1="{y}" x2="{a}" y2="{b}" stroke="{color}" stroke-width="{width}" {extra}/>')
    def point(x,y,k):
        if k==1:q.append(f'<circle cx="{x}" cy="{y}" r="5.5" fill="{c[k]}"/>')
        else:q.append(f'<rect x="{x-5}" y="{y-5}" width="10" height="10" fill="{c[k]}"/>')
    text(38,50,'In SBMA mice, both size profiles shift. Grip follows different paths.',28,weight=700)
    text(38,85,'Estimated treatment differences from vehicle, read from published group means',20,gray)
    for k,x in enumerate([60,297],1):
        line(x,126,x+35,126,c[k],3);point(x+18,126,k);text(x+47,132,ARM[k],18,c[k],weight=700)
    g=(GRIP[0]-GRIP[1:])/621*100
    raw=1021.4-TOP
    p=raw/raw.sum(axis=1,keepdims=True)
    v=(p[0]-p[1:]).cumsum(axis=1)[:,:-1]*100
    a=lambda u:459-u*14
    for i,(t,s,tag,axis,mat) in enumerate([
        ('Grip over nine displayed weeks','Difference in % of baseline grip, points','Week of age',np.arange(17,26),g),
        ('Larger fiber share at each cutoff','Difference in share above cutoff, points','Area cutoff in µm²',np.arange(800,2401,200),v)]):
        l=49+i*564
        text(l,186,t,22,weight=700)
        text(l,214,s,16,gray)
        bx=lambda j:l+54+54*j
        for n in range(-5,16,5):
            line(bx(0)-7,a(n),bx(8)+6,a(n),c[0] if n==0 else '#d4dfe3',1.8 if n==0 else 1)
            text(bx(0)-19,a(n)+6,str(n).replace('-','−'),16,gray,'end')
        for j,u in enumerate(axis):
            text(bx(j),554,u,15,gray,'middle')
        text(bx(4),584,tag,16,c[0],'middle',700)
        for k in [2,1]:
            y=a(mat[k-1])
            for j in range(1,len(y)):line(bx(j-1),y[j-1],bx(j),y[j],c[k],3,'stroke-dasharray="7 4"' if k==2 else '')
            for j,vv in enumerate(y):point(bx(j),vv,k)
    line(38,605,1132,605,'#cbdce0',1.5)
    text(38,632,'The plots use different outcomes. Repeated weeks and nested area thresholds share observations.',17,gray)
    text(38,660,'From Gromova et al. (2025), Fig. 5A and C. P63a,e. Descriptive estimates. Cage allocation details unknown.',16,gray)
    out.write_text('\n'.join(q+['</g></svg>'])+'\n')


if __name__=='__main__':draw(Path(sys.argv[1]))
