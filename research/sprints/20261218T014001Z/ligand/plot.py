"""P60d. Standalone, deterministic summary using only derived correlations."""
import sys,csv,html
from pathlib import Path
def render(folder,path):
    rows=list(csv.DictReader((folder/'cpm_all.csv').open()))
    data={(r['A'],r['B'],r['contrast']):float(r['pearson']) for r in rows if int(r['threshold'])==5}
    ink='#132f46';muted='#465c6c';p='#ac4927';q='#006c69';b='#ffffff'
    out=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 925 460" width="925" height="460" role="img">',
         '<title>Using a different control for each response weakens three apparent similarities</title>',
         '<desc>Across 10,751 genes, three EDA-A2 associations shrink near zero with split controls. The LIF and OSM association remains strong.</desc>',
         '<rect width="925" height="460" fill="#ffffff"/>']
    def text(x,y,s,size=16,color=ink,weight=400,anchor='start'):
        out.append(f'<text x="{x}" y="{y}" font-family="Arial, sans-serif" font-weight="{weight}" font-size="{size}" fill="{color}" text-anchor="{anchor}">{html.escape(s)}</text>')
    def line(a,j,c,k,color,width=1):
        out.append(f'<path d="M{a:.2f} {j}L{c:.2f} {k}" stroke="{color}" stroke-width="{width}"/>')
    def dot(x,y,color,r=6):
        out.append(f'<circle cx="{x:.2f}" cy="{y}" r="{r}" fill="{color}" stroke="{b}" stroke-width="1"/>')
    def pt(v):return 262+540*v
    text(28,37,'A shared control changes which responses look alike',27,ink,700)
    text(28,66,'Correlation of RNA changes across 10,751 genes in mouse myotubes',17,muted)
    dot(36,99,p);text(52,105,'Two controls shared',15,p,700)
    dot(268,99,q);text(284,105,'Separate controls, both assignments',15,q,700)
    text(893,105,'Pearson r',14,muted,400,'end')
    for v in [-.1,0,.2,.4,.6,.8]:
        line(pt(v),123,pt(v),346,'#96a7b0' if v==0 else '#dce6e9',1.4 if v==0 else 1)
        text(pt(v),368,('0' if v==0 else f'{v:.1f}').replace('-','−'),14,muted,400,'middle')
    for i,(a,c,title) in enumerate([('IL6','EDA','IL-6 and EDA-A2'),('LIF','EDA','LIF and EDA-A2'),
                                    ('OSM','EDA','OSM and EDA-A2'),('LIF','OSM','LIF and OSM')]):
        y=148+58*i
        text(28,y+6,title,16,ink,700)
        x=data[a,c,'shared']
        lo,hi=sorted([data[a,c,k] for k in ['split12','split21']])
        line(pt(hi),y,pt(x),y,'#a3b3bd',2)
        line(pt(lo),y,pt(hi),y,q,2.7)
        dot(pt(lo),y,q,5.8);dot(pt(hi),y,q,5.8);dot(pt(x),y,p,7)
        text(725,y+5,f'{x:.2f}',15,p,700)
        text(779,y+5,(f'{lo:+.2f} to {hi:+.2f}' if abs(lo)>=.005 else f'0.00 to {hi:+.2f}').replace('-','−'),14,q,700)
    line(28,386,895,386,'#c1d2d8')
    text(28,409,'Each exposure has two libraries. Splitting the shared pair leaves one control for each response.',15,muted)
    text(28,433,'GSE245799 and GSE222208  ·  Mean log₂(CPM + 0.5) change  ·  Descriptive sensitivity check  ·  P60d',14,muted)
    out.append('</svg>')
    path.write_text('\n'.join(out)+'\n')
if __name__=='__main__':render(*map(Path,sys.argv[1:]))
