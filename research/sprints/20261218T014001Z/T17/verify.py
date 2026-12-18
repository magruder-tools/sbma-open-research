"""Independent checks for T17 from rounded means, SDs, extrema and tabulated counts."""
from csv import DictReader
from pathlib import Path
from math import sqrt
base=Path(__file__).resolve().parent
def read(name):
 with (base/(name+'.csv')).open() as f:return list(DictReader(f))
def close(a,b):assert abs(float(a)-float(b))<1e-6,(a,b)

v={(r['metric'],r['arm'],int(r['week'])):r for r in read('sequence')}
def score(arm,w,target):
 r=v['QOL',arm,w]
 n=int(r['n']);m=float(r['score_m'])
 return ((n*(m-.05)-(n-target)*int(r['score_hi']))/target,
         (n*(m+.05)-(n-target)*int(r['score_lo']))/target)
def move(arm,w0,w1,n):
 x,y=score(arm,w0,n),score(arm,w1,n)
 return y[0]-x[1],y[1]-x[0]
def gap(w0,w1):
 a,b=move('A',w0,w1,97),move('P',w0,w1,98)
 return b[0]-a[1],b[1]-a[0]
lo,hi=gap(48,72)
assert lo>.59 and hi<1.17
print('Switch-period difference from raw level rows only',lo,hi)
r=read('reversal')[0];u,w=gap(24,72)
close(u/2,r['rounded_level_min']);close(w/2,r['rounded_level_max'])
r=read('periods')[1]
close(38/98+37/97,r['unrounded_min'])
close(38/98+50/97,r['unrounded_max'])
r=read('curvature')[0]
close(2*(85/97-15/98)-(98/97+16/98)-(48/97-53/98),r['sum_lower'])
close(.50-2*6.15/97-3*7.85/97-7.15/98,r['printed_lower'])
d=read('without_p')
assert min(float(x['gap_min']) for x in d)>.0027
# At total 77 and top-ten sum 76, the least possible sum of squares exceeds the maximum.
assert 100+66**2/9+15*9+25+49+62**2/49>99*2.855**2+77**2/100
# Equivalent ANCOVA fit on final rather than change, using 06DB week-24 QOL.
b=(99*(3.43**2+3.28**2-2.85**2)+98*(3.80**2+3.83**2-2.91**2))/(2*(99*3.43**2+98*3.80**2))
first=[x for x in read('blind') if x['study']=='6' and x['metric']=='QOL' and x['week']=='24' and x['adjusted']=='1'][0]
close(77/100+9/99+(1-b)*(-.6),first['estimate'])
e={(r['event'],r['days']):r for r in read('onset_inference')}
for k,ns in [('libido_decreased',(6,0,0)),('hot_flush',(4,4,0)),('nasopharyngitis',(7,10,7)),('any',(47,47,50))]:
 for key,n in zip(('d0_83','d84_167','d168_251'),ns):assert int(e[k,key]['switch_derived_n'])==n
print('OK. Score reversal, period and adjacent-window bounds, deletion certificate, baseline adjustment and safety subtraction audited.')
