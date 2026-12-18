#!/usr/bin/env python3
"""W13 | Draw an original summary from the reconstructed aggregate counts."""
from pathlib import Path
from html import escape
from patterns import V,Q,N

w,h=1020,545
deep='#162941'
slate='#43556B'
blue='#07578A'
orange='#A43F0D'
green='#087061'
data=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" role="img" aria-labelledby="title detail">',
      '<title id="title">Two signs on swallowing films by swallowing item score</title>',
      '<desc id="detail">Participants with SBMA scoring four had more frequent vallecular residue than controls and similar frequency of piecemeal swallowing. Ranges show how many had the first finding without the second, allowing all possible overlap.</desc>',
      '<rect width="100%" height="100%" fill="#FFFFFF"/>',
      '<g font-family="DejaVu Sans, Arial, sans-serif">']
def text(x,y,t,color=slate,size=16,weight=400,anchor='start'):
    data.append(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" text-anchor="{anchor}" fill="{color}">{escape(str(t))}</text>')
def line(x1,y1,x2,y2,color='#D1DBE5',width=1):
    data.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{color}" stroke-width="{width}"/>')
def dot(x,y,color,r=5):
    data.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{color}"/>')
text(32,41,'Swallowing films by ALSFRS-R swallowing score',deep,27,700)
text(32,70,'Each point shows the share of participants with that finding on a qualitative review.',slate,17)
dot(40,105,blue,6)
text(54,111,'Vallecular residue',blue,16,700)
dot(252,105,orange,6)
text(266,111,'Piecemeal swallowing',orange,16,700)
line(510,105,545,105,green,6)
text(558,111,'First finding without second, possible range',green,16,700)

X=270
L=600
groups=[('Healthy controls','53 men'),('SBMA, score 4','58 men'),('SBMA, score below 4','53 men')]
for y in (160,265,370):
    data.append(f'<rect x="28" y="{y}" width="960" height="94" rx="7" fill="{("#F0F7F8" if y==265 else "#F7F9FB")}"/>')
for i in range(6):
    x=X+L*i/5
    line(x,156,x,465)
    text(x,148,str(20*i)+'%',slate,14,400,'middle')
for i,((label,nlabel),n,v,q) in enumerate(zip(groups,N,V,Q)):
    y=160+105*i
    text(42,y+40,label,deep,17,700)
    text(42,y+64,nlabel,slate,15)
    for j,(num,color) in enumerate(((v,blue),(q,orange))):
        x=X+L*num/n
        yy=y+21+j*26
        dot(x,yy,color,6)
        text(x+13,yy+5,f'{num}/{n}   {100*num/n:.1f}%',color,15,700)
    low,high=max(0,v-q),min(v,n-q)
    x1=X+L*low/n
    x2=X+L*high/n
    line(x1,y+74,x2,y+74,green,5)
    for x in [x1,x2]:
        line(x,y+66,x,y+82,green,3)
    text(x2+15,y+79,f'{100*low/n:.1f}–{100*high/n:.1f}%',green,15,700)
text(32,495,'Ranges reflect unknown overlap within each group. They exclude sampling uncertainty.',deep,16)
text(32,523,'AI-assisted exploratory calculation using Banno et al. 2017, Figure 1A–B • W13k',slate,14)
data.extend(['</g>','</svg>'])
Path('patterns.svg').write_text('\n'.join(data)+'\n',encoding='utf-8')
