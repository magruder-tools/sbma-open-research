"""M07. Aggregate correlations and assumptions behind one residual association."""
from pathlib import Path
from xml.sax.saxutils import escape
import sys
import pandas as pd

def main(folder,dest):
 dat=pd.read_csv(dest/'serum_partial.csv')
 q=dat[(dat.measure=='Creatinine')&dat.t_known].set_index('outcome')
 robust=pd.read_csv(dest/'serum_certificate.csv').iloc[0]
 assert robust.unresolved==0 and robust.min_numerator==233
 fg='#152f41';muted='#486176';accent='#087665';grid='#d4dfe3';shade='#eaf5f3'
 out=['<svg xmlns="http://www.w3.org/2000/svg" width="1120" height="593" viewBox="0 0 1120 593" role="img" aria-labelledby="h d">',
 '<title id="h">Serum creatinine and function in one SBMA cohort</title>',
 '<desc id="d">After adjusting for measured lean mass, the partial correlation with modified QMG is minus 0.457. Including cystatin C cannot erase the negative sign, assuming matched samples. The same sign constraint does not apply to the other three measures.</desc>',
 '<rect width="1120" height="593" fill="#ffffff"/><g font-family="Arial, Helvetica, sans-serif">']
 def t(x,y,s,n=16,c=fg,b=400,a='start'):
  out.append(f'<text x="{x:.1f}" y="{y:.1f}" font-size="{n}" fill="{c}" font-weight="{b}" text-anchor="{a}">{escape(s)}</text>')
 def rect(x,y,w,h,c):out.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" fill="{c}"/>')
 def dot(x,y,on):out.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="6" stroke="{accent if on else muted}" stroke-width="2" fill="{accent if on else "white"}"/>')
 t(36,44,'Serum creatinine and muscle endurance at similar measured lean mass',25,fg,700)
 t(37,76,'65 men with spinal and bulbar muscular atrophy    •    Cross-sectional correlations    •    Higher modified QMG scores mean worse function',16,muted)
 x=lambda r:495+400*r
 rect(28,173,727,60,shade)
 for j in range(-3,4):
  v=j/5
  rect(x(v),155,1.5,285,grid if j else muted)
  t(x(v),466,f'{v:.1f}'.replace('-','−'),14,muted,400,'middle')
 t(37,131,'Motor measure',17,fg,700)
 dot(258,125,False);t(275,131,'Reported Pearson r',16,muted)
 dot(480,125,True);t(497,131,'After lean mass adjustment',16,accent,700)
 for j,(k,label) in enumerate([('modified_QMG','Modified QMG'),('Grip','Grip strength'),('SBMAFRS','SBMAFRS'),('ALSFRS-R','ALSFRS-R')]):
  y=204+j*69
  t(37,y+5,label,17,fg,700 if not j else 400)
  a=x(q.loc[k].observed_r);value=q.loc[k].alst_adjusted;b=x(value)
  rect(min(a,b),y-1,abs(a-b),2,muted)
  dot(a,y,False);dot(b,y,True)
  t(b+(17 if value<0 else -17),y+6,f'{value:+.3f}'.replace('-','−'),16,accent,700,'start' if value<0 else 'end')
 rect(774,108,1,366,grid)
 t(799,135,'Adding cystatin C',19,fg,700)
 for j,line in enumerate(['The exact partial correlation','is unknown. Its sign can still','be checked for modified QMG.']):t(799,174+23*j,line,16)
 t(797,275,'r < −0.233',32,accent,700)
 for j,line in enumerate(['This bound holds for every','compatible pair of missing','correlations if the same men','contributed to all measures.']):t(799,311+23*j,line,16)
 t(799,433,'It does not ensure P < 0.05.',16,fg,700)
 t(36,509,'Lean mass is appendicular lean soft tissue measured by DXA. The calculations assume linear relationships in the same sample.',15,muted)
 t(36,538,'The associations do not establish a biological mechanism or predict a person’s course.',15,muted)
 t(36,572,'Source     Hijikata et al. (2016), Figure 1A, Figures S1–S2 and Table S1    •    M07 preliminary reconstruction',14,muted)
 out.append('</g></svg>')
 (dest/'serum_outcomes.svg').write_text('\n'.join(out)+'\n')
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))
