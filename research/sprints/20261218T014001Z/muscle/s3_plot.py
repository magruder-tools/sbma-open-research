"""M03. Render only the distribution of summary correlations under all within-diagnosis shuffles."""
from pathlib import Path
from xml.sax.saxutils import escape
import sys
import numpy as np
from scipy.stats import t
import figure_s3,s3_check
def main(folder,dest):
 tab=figure_s3.centers(folder,'weighted')
 x,y=tab.T;xp,yp=x-x.mean(),y-y.mean()
 corr=(yp[figure_s3.permutations()]@xp)/(np.linalg.norm(xp)*np.linalg.norm(yp))
 critical=t.ppf(.975,7);critical=critical/np.sqrt(critical**2+7)
 pooled,inside,_=s3_check.correlation(tab)
 assert (corr>critical).sum()==208 and len(corr)==216
 low,high=.64,.92
 edges=np.linspace(low,high,29)
 yes=np.histogram(corr[corr>critical],bins=edges)[0];no=np.histogram(corr[corr<=critical],bins=edges)[0]
 assert (yes+no).sum()==len(corr)
 text_color='#152f41';muted='#475e6d';teal='#117668';amber='#b8471d';grid='#d3dfe4'
 width=1020;height=565
 out=[f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" width="{width}" height="{height}" role="img" aria-labelledby="h d">',
 '<title id="h">The pooled protein–creatine correlation survives most within-group shuffles</title>',
 '<desc id="d">In 208 out of 216 possible within-diagnosis pairings, an ordinary two-sided pooled correlation test would give P less than 0.05. The reconstructed within-diagnosis correlation is minus 0.022.</desc>',
 f'<rect width="{width}" height="{height}" fill="#ffffff"/><g font-family="Arial, Helvetica, sans-serif">']
 def text(x,y,txt,size=16,color=text_color,weight=400,anchor='start'):
  out.append(f'<text x="{x:.2f}" y="{y:.2f}" text-anchor="{anchor}" font-size="{size}" font-weight="{weight}" fill="{color}">{escape(txt)}</text>')
 def rect(x,y,w,h,fill):
  out.append(f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" fill="{fill}"/>')
 def vertical(x,y1,y2,color,width=2):
  out.append(f'<path d="M{x:.2f} {y1} V{y2}" fill="none" stroke="{color}" stroke-width="{width}" stroke-dasharray="5,4"/>')
 text(34,41,'Most pairings still give a strong pooled correlation',27,weight=700)
 text(35,72,'Human autopsy muscle    •    SLC6A8 protein relative to GAPDH and intramuscular creatine',17,muted)
 text(36,116,'Number of pairings',16,weight=700)
 left=64;right=617;base=417;ytop=160
 x=lambda v:left+(right-left)*(v-low)/(high-low)
 top=5*np.ceil((yes+no).max()/5)
 y=lambda n:base-(base-ytop)*n/top
 for tick in np.arange(0,top+1,5):
  rect(left,y(tick),right-left,1,grid)
  text(left-9,y(tick)+5,str(int(tick)),13,muted,400,'end')
 for i,n in enumerate(no+yes):
  if no[i]:rect(x(edges[i])+.7,y(no[i]),x(edges[i+1])-x(edges[i])-1.4,base-y(no[i]),amber)
  if yes[i]:rect(x(edges[i])+.7,y(n),x(edges[i+1])-x(edges[i])-1.4,y(no[i])-y(n),teal)
 for value in np.linspace(.64,.92,8):text(x(value),base+20,f'{value:.2f}',14,muted,400,'middle')
 vertical(x(critical),151,420,amber)
 text(x(critical),143,'P = 0.05',14,amber,700,'middle')
 vertical(x(pooled),151,420,text_color)
 text(x(pooled),143,'Observed r = 0.777',15,text_color,700,'middle')
 text((left+right)/2,468,'Pooled Pearson correlation',16,weight=700,anchor='middle')
 text(660,145,'208 of 216',36,teal,700)
 for i,s in enumerate(['possible pairings within diagnosis','give an ordinary pooled P < 0.05.']):text(660,178+i*24,s,17,weight=700)
 rect(660,224,320,1,grid)
 text(660,266,'After centering by diagnosis',18,weight=700)
 text(660,308,'r = '+f'{inside:.3f}'.replace('-','−'),28,weight=700)
 text(660,339,'Conditional permutation P = 0.903',16,muted)
 text(660,380,'The three diagnoses had different',16)
 text(660,403,'trends. Each had only three people.',16)
 text(35,510,'The shuffle preserves group averages and mixes the protein and creatine pairings within each diagnosis.',15,muted)
 text(35,540,'Source     Hijikata et al. (2016), Figure S3    •    M03 reconstruction from plotted markers, preliminary',14,muted)
 out.append('</g></svg>')
 (dest/'hijikata_shuffle.svg').write_text('\n'.join(out)+'\n')
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))
