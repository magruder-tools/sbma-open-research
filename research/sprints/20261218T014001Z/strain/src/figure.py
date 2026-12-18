"""Plot calculated fractions on each of 19 mouse autosomes, no source images."""
import csv,sys
from pathlib import Path
from html import escape
d=Path(sys.argv[1])
arr=list(csv.DictReader((d/'chromosomes.csv').open()))
f={(int(r['chr']),r['reference']):float(r['fraction']) for r in arr if r['bases']=='31' and r['W_block']=='first'}
six={6,10,13,14,17,18}
dark='#132d42';muted='#486177';amber='#ab4809';teal='#006768';grey='#6c7583';thin='#cfdae3'
svg=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 990 942" width="990" height="942" role="img">',
     '<title>Two mouse RNA sources share the same six low chromosomes, but differ in magnitude</title>',
     '<desc>The lowest six chromosomes for the A/J base are 6, 10, 13, 14, 17 and 18 in both nominal wild type and MN1. Chromosome 14 differs by 46 percentage points. NSC-34 differs in pattern.</desc>',
     '<rect width="990" height="942" fill="white"/>']
def label(x,y,s,size=16,colour=dark,bold=False,anchor='start'):
    svg.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{colour}" font-weight="{"bold" if bold else "normal"}" font-family="Helvetica,Arial,sans-serif" text-anchor="{anchor}">{escape(str(s))}</text>')
def line(x1,y1,x2,y2,c=thin,w=1):
    svg.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{c}" stroke-width="{w}"/>')
def mark(x,y,n):
    if n=='W':
        svg.append(f'<circle cx="{x}" cy="{y}" r="5.0" fill="{teal}"/>')
    elif n=='MN1':
        svg.append(f'<rect x="{x-4.4}" y="{y-4.4}" width="8.8" height="8.8" fill="{amber}"/>')
    else:
        svg.append(f'<path d="M{x-4.5} {y+3.4} L{x} {y-4.6} L{x+4.5} {y+3.4} Z" fill="{grey}"/>')
label(35,34,'X11a    /    MOUSE RNA    /    FIRST READ BLOCK',14,muted,True)
label(35,77,'The same six chromosomes stand out in both groups',32,dark,True)
label(35,110,'Mean fraction of RNA bases matching A/J at covered strain markers, by autosome',20,muted)
for x,s,n,c in [(45,'Nominal wild type (W)','W',teal),(320,'MN1 controls','MN1',amber),(537,'NSC-34 controls','NSC34',grey)]:
    mark(x,146,n);label(x+15,152,s,18,c,True)
def position(v):return round(112+v*462,1)
for j in range(1,20):
    cy=189+j*33
    if j in six:svg.append(f'<rect x="28" y="{cy-15}" width="934" height="31" fill="#edf4f6"/>')
for j in range(0,101,25):
    x=position(j/100)
    line(x,200,x,833)
    label(x,191,str(j)+'%',15,muted,False,'middle')
label(39,191,'Chr.',15,muted,True)
for x,s,c in [(708,'W',teal),(823,'MN1',amber),(945,'NSC-34',grey)]:
    label(x,191,s,16,c,True,'end')
for j in range(1,20):
    y=189+33*j
    h=j in six
    label(63,y+6,j,17,dark,h,'end')
    line(112,y,574,y,'#dbe4e9')
    a,b,c=[f[j,n] for n in ('W','MN1','NSC34')]
    for v,off,n,col,tx in [(a,-8,'W',teal,708),(b,0,'MN1',amber,823),(c,8,'NSC34',grey,945)]:
        mark(position(v),y+off,n)
        label(tx,y+6,f'{v:.1%}',17,col,h,'end')
line(28,842,962,842,dark)
label(35,872,'Shaded rows mark the six lowest values for W. The pooled MN1 controls share all six.',18,dark,True)
label(35,898,'RNA abundance, chromosome copy number and coverage can alter these fractions.',16,muted)
label(35,923,'GSE193539, GSE111775 and GSE125654   ·   31-base windows   ·   Descriptive mouse comparison',15,muted)
svg.append('</svg>')
(d/'chromosomes.svg').write_text('\n'.join(svg)+'\n')
