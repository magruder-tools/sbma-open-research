"""Aggregate bins of the 8-week two-workbook comparison. Pure SVG."""
import sys,math
from pathlib import Path
from xml.sax.saxutils import escape
import numpy as np,pandas as pd
from acquire import get

def main(folder,dest):
 a=pd.read_excel(get('amirdata',folder),sheet_name=2).set_index('ensembl_gene_id')
 b=pd.read_excel(get('march',folder),sheet_name='DEGs 2M').set_index('ensembl')
 shared=b.index.intersection(a.index)
 x=b.log2FoldChange[shared].to_numpy();y=a.log2FoldChange[shared].to_numpy()
 same=(x*y>0).sum()
 assert len(x)==435 and same==429 and ((x>0)&(y>0)).sum()==157 and ((x<0)&(y<0)).sum()==272
 limit=max(9,int(max(np.ceil(abs(x).max()),np.ceil(abs(y).max()))))
 limit=3*math.ceil(limit/3);step=1
 bins=np.arange(-limit,limit+step,step)
 counts=np.histogram2d(x,y,bins=(bins,bins))[0]
 assert counts.sum()==len(x)
 w,h=1040,635
 c='#1b3345';muted='#4d6576';blue='#117569';amber='#bb511a'
 svg=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" role="img" aria-labelledby="title desc">',
    '<title id="title">Disease and treatment changes in two mouse muscle workbooks</title>',
    '<desc id="desc">Among 435 genes reported in both comparisons, 157 increased in both, 272 decreased in both and 6 changed in opposite directions. The signs of the treatment comparison need verification.</desc>',
    f'<rect width="{w}" height="{h}" fill="white"/>',
    '<g font-family="DejaVu Sans, Arial, sans-serif">']
 def text(x,y,s,size=16,color=c,weight=400,anchor='start',angle=0):
  svg.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" fill="{color}" font-weight="{weight}" transform="rotate({angle} {x} {y})">{escape(s)}</text>')
 def rect(x,y,w,h,col,alpha=1):
  svg.append(f'<rect x="{x:g}" y="{y:g}" width="{w:g}" height="{h:g}" fill="{col}" fill-opacity="{alpha:.4f}"/>')
 def circle(x,y,r,col):
  svg.append(f'<circle cx="{x:g}" cy="{y:g}" r="{r:.4f}" fill="{col}"/>')
 text(36,42,'The nominal treatment changes track the disease direction',26,c,700)
 text(37,72,'Mouse quadriceps     •     Shared genes in two published lists     •     Log₂ fold changes',17,muted)
 left=102;top=108;side=414;inc=side/(2*limit)
 def px(v):return left+(v+limit)*inc
 def py(v):return top+(limit-v)*inc
 rect(left,top,side,side,'#f9f9f8')
 rect(px(0),top,side/2,side/2,'#e7f4f1')
 rect(left,py(0),side/2,side/2,'#e7f4f1')
 for v in range(-limit,limit+1,3):
  color='#a8bcc6' if v==0 else '#dce4e8'
  rect(px(v),top,1,side,color);rect(left,py(v),side,1,color)
  text(px(v),top+side+22,str(v),14,muted,400,'middle')
  text(left-12,py(v)+5,str(v),14,muted,400,'end')
 scale=min(10.5,inc*.48)/math.sqrt(counts.max())
 for i,j in zip(*np.nonzero(counts)):
  a,b=bins[i]+.5,bins[j]+.5
  circle(px(a),py(b),math.sqrt(counts[i,j])*scale,blue if a*b>0 else amber)
 text(left+side/2,577,'8-week AR100Q versus wild type',16,c,600,'middle')
 text(40,top+side/2,'13-week treated versus AR100Q',16,c,600,'middle',-90)
 text(566,141,'429 of 435',40,blue,700)
 text(566,174,'changed in the same direction',20,c,600)
 text(566,218,'157 rose in both comparisons',17,blue)
 text(566,247,'272 fell in both comparisons',17,blue)
 text(566,276,'6 moved in opposite directions',17,amber)
 rect(566,303,426,1,'#ccd8df')
 text(566,342,'302 of 303',30,c,700)
 text(566,373,'genes called rescued within this overlap',16,c)
 text(566,398,'followed the external disease direction.',16,c)
 text(566,445,'A check on sample labels and comparability',16,muted)
 text(566,469,'is needed before interpreting these changes.',16,muted)
 text(566,511,'Genes per 1 × 1 bin',15,c,600)
 for i,n in enumerate([1,5,10,int(counts.max())]):
  circle(582+92*i,543,math.sqrt(n)*scale,blue)
  text(598+92*i,548,str(n),14,c)
 text(36,613,'Source     Marchioretti et al. and Prakasam et al. (2023), Supplementary Data 1     •     M06 exploratory audit',14,muted)
 svg.append('</g></svg>')
 (dest/'workbook_direction.svg').write_text('\n'.join(svg)+'\n')
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))
