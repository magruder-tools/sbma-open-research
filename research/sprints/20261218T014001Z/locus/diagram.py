"""Summary coefficient plot for three local markers and a distant contrast."""
from pathlib import Path
import math,sys
from paired import load,subset,IDS,SITES

def figure(cache,projection,out):
    data=[load(cache,p) for p in ['olink','soma']]
    o=subset(data[0],IDS[0])
    o.update(subset(data[0],IDS[0],'trans'))
    s=subset(data[1],IDS[1])
    pred={r[0]:float(r[4]) for r in [l.split() for l in Path(projection).read_text().splitlines()]
          if len(r)==5 and r[0].startswith('X_')}
    layers=['<svg xmlns="http://www.w3.org/2000/svg" width="1020" height="551" viewBox="0 0 1020 551">',
            '<title>One local EDA2R coding association can predict much of an apparent AR association</title>',
            '<desc>Olink estimates closely match reference projections near the androgen receptor gene. A more distant peak is underpredicted. The other platform gives small, uncertain estimates for the local markers.</desc>',
            '<rect width="1020" height="551" fill="white"/>']
    ink='#102b3b';muted='#405568';blue='#115a88';gold='#aa4316';green='#007862'
    def txt(x,y,t,size=16,fill=ink,weight=400,anchor='start'):
        layers.append(f'<text x="{x}" y="{y}" fill="{fill}" font-family="Arial, sans-serif" font-size="{size}" font-weight="{weight}" text-anchor="{anchor}">{t}</text>')
    def line(x,y,X,Y,color,width=1):
        layers.append(f'<line x1="{x}" y1="{y}" x2="{X}" y2="{Y}" stroke="{color}" stroke-width="{width}"/>')
    def dot(x,y,col):
        layers.append(f'<circle cx="{x}" cy="{y}" r="6" fill="{col}"/>')
    def mark(x,y):
        layers.append(f'<path d="M{x} {y-7} l7 7 -7 7 -7 -7 Z" stroke="{green}" stroke-width="2.6" fill="white"/>')
    def pos(v):return round(617+660*v,2)
    txt(26,35,'How well does linkage predict Olink estimates?',25,ink,700)
    txt(26,62,'MESA associations with transformed blood measurements  ·  Coefficients per coded allele',17,muted)
    dot(33,94,blue);txt(49,100,'Olink',16,blue,700)
    dot(143,94,gold);txt(159,100,'SomaScan',16,gold,700)
    mark(309,94);txt(328,100,'Projection from rs1385699 and reference linkage',16,green,700)
    line(28,116,987,116,'#b4c1c9')
    for z in [-.4,-.2,0,.2,.4]:
        line(pos(z),123,pos(z),431,'#c6d4da' if z else '#748894',1 if z else 2)
        txt(pos(z),455,'0' if not z else f'{z:+.1f}'.replace('-','−'),16,muted,400,'middle')
    for i,(key,name,sub) in enumerate([(SITES[1385699],'rs1385699 T','EDA2R · R57K, model input'),
                                      (SITES[2497935],'rs2497935 G','AR haplotype marker'),
                                      (SITES[6152],'rs6152 A','AR · near CAG tract'),
                                      ('X_54404242_T_C','rs3021315 C','Distant X peak')]):
        y=159+i*77
        txt(26,y-4,name,18,ink,700)
        txt(26,y+19,sub,15,muted)
        for points,dy,col in [(o,-12,blue),(s,13,gold)]:
            if key not in points:
                layers.append(f'<rect x="266" y="{y+2}" width="315" height="23" fill="white"/>')
                txt(279,y+19,'SomaScan estimate absent from deposit',15,muted)
                continue
            b=points[key]['beta']
            h=1.96*points[key]['se']
            line(pos(b-h),y+dy,pos(b+h),y+dy,col,3.3)
            dot(pos(b),y+dy,col)
        if i:mark(pos(pred[key]),y)
        if i<3:line(26,y+39,987,y+39,'#dee7ea')
    txt(26,489,'Bars show pointwise 95% intervals. Diamonds use 1000 Genomes phase 3, centered within panels.',16,ink)
    txt(26,514,'Projections are illustrative. No interval for linkage transport is shown. No SBMA genotypes were used.',16,ink)
    txt(26,538,'L06e and L07  ·  Nicholas et al. 2026  ·  Zenodo 17642645  ·  AI-assisted, preliminary',14,muted)
    Path(out).write_text('\n'.join(layers+['</svg>'])+'\n')

if __name__=='__main__':figure(*sys.argv[1:])
