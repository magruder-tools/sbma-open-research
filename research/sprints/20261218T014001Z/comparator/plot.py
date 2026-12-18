"""X03. Render the calculated within-library balance as a static vector chart."""
from pathlib import Path
import csv, sys
from html import escape

def draw(root):
    with (root/'balance.csv').open() as f:
        tab = {r['group']: r for r in csv.DictReader(f)}
    ink='#152f40'
    muted='#506575'
    teal='#007467'
    amber='#aa491f'
    svg=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1080 670" width="1080" height="670" role="img" aria-labelledby="t d">',
         '<title id="t">The control group changes the direction of improvement</title>',
         '<desc id="d">A log expression ratio averages 5.28 in nominal untreated mutant muscle, close to external healthy values 5.25 and 5.42. The nominal treated group is at minus 0.71, near the reported wild type at minus 1.63.</desc>',
         '<rect width="1080" height="670" fill="white"/>',
         '<g font-family="DejaVu Sans, Arial, sans-serif">']
    def txt(x,y,t,size=18,c=ink,anchor='start',weight=400):
        svg.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" font-weight="{weight}" fill="{c}">{escape(t)}</text>')
    def line(x1,x2,y1,y2,color='#dee5e7',width=1):
        svg.append(f'<line x1="{x1:.2f}" x2="{x2:.2f}" y1="{y1}" y2="{y2}" stroke="{color}" stroke-width="{width}"/>')
    def scale(v):
        return 325+(float(v)+2)*77
    txt(32,35,'X03    /    MOUSE QUADRICEPS    /    EXPLORATORY',16,teal,weight=700)
    txt(32,78,'Which baseline is the treated group approaching?',32,weight=700)
    txt(32,113,'Mean of log₂ count ratios for 109 disease-up genes versus 59 disease-down genes.',20,muted)
    txt(32,143,'Each dot is a group mean. The line spans the lowest to highest library value.',19,muted)
    for j in range(-2,7):
        line(scale(j),scale(j),200,515,'#a4b5bd' if not j else '#dbe4e8',1.5 if not j else 1)
        txt(scale(j),543,str(j).replace('-','−'),17,muted,'middle')
    txt(32,184,'ORIGINAL LABELS',15,amber,weight=700)
    txt(1047,184,'MEAN',15,muted,'end',700)
    txt(32,394,'EXTERNAL CONTROLS',15,teal,weight=700)
    for g,l,y,c in [('W','Wild type',218,amber),('D','AR100Q · saline',273,amber),('T','AR100Q · treated',328,amber),
                    ('Mveh','Male vehicle',428,teal),('midWT','Two-month wild type',487,teal)]:
        row=tab[g]
        lo,mean,hi=[scale(row[k]) for k in ('min','mean','max')]
        txt(32,y+6,l,19)
        txt(279,y+6,'n='+row['n_libraries'],15,muted,'end')
        line(lo,hi,y,y,c,5)
        for pos in (lo,hi):
            line(pos,pos,y-8,y+8,c,2)
        svg.append(f'<circle cx="{mean:.2f}" cy="{y}" r="8" fill="{c}" stroke="white" stroke-width="2"/>')
        txt(1047,y+7,format(float(row['mean']),'.2f').replace('-','−'),21,c,'end',700)
    line(32,1047,566,566)
    txt(32,596,'The same treated samples look closer to the original wild type and farther from both external controls.',18,ink,weight=400)
    txt(32,625,'The genes were selected in the original study. The ratios cancel library depth, but other technical effects remain.',16,muted)
    txt(32,651,'GSE193539, GSE202787 and GSE221480  •  AI-assisted reanalysis  •  No inference of treatment benefit or harm',15,muted)
    (root/'balance.svg').write_text('\n'.join(svg+['</g>','</svg>','']))
if __name__=='__main__':draw(Path(sys.argv[1]))
