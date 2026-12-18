"""Two contextual comparisons with different populations and schedules."""
from contrast import *
def phase2():
 # Centers of the open circles on K100 PDF p. 19 Fig 2.7.2.3-6.
 # pdftoppm -f 19 -l 19 -scale-to 1725 -singlefile -png K100.pdf F
 # convert F.png -crop 920x730+118+105 +repage graph.png
 # In crop pixels, zero tick y=466, upper tick 8 at y=100.5.
 w=[0,4,8,12,24,36,48];x=[314,383,454,524,594,664,734];y=[164,208,202,210,225,204,163]
 values=dict(zip(w,[(466-k)*8/365.5 for k in y]))
 for i,k in enumerate(w):
  dip=.5*(values[0]+values[48])-values[k] if k not in [0,48] else None
  local=.5*(values[k-12]+values[k+12])-values[k] if k in [12,24,36] else None
  yield [k,x[i],y[i],values[k],dip,local]
def nih():
 # Fernandez-Rhodes et al., Table 2, placebo arm. Units ng/dL converted to ng/mL.
 for name,means,sd in [('total',[627,497,542],[181,226,192]),('free',[14.5,10.5,10.0],[4.8,3.7,3.0]),('DHT',[44.6,44.2,41.8],[18.4,23.3,19.1])]:
  a,b,c=np.array(means)/100
  d,e,f=np.array(sd)/100
  # SE scale ignoring selection. Different n, so separate marginal estimates.
  se=.5*d/sqrt(25)+(e+.5*f)/sqrt(23)
  q=.5*(a+c)-b
  yield [name,a,b,c,(a-b)/a,q,q/(.5*(a+c)),se,q-t.ppf(.975,22)*se,q+t.ppf(.975,22)*se]
if __name__=='__main__':
 write('phase2','week x_px y_px approximate_mean endpoint_average_minus_visit local_dip_12wk',phase2())
 write('nih','analyte baseline month12 month24 reduction_fraction_at12 dip12 dip_fraction se_scale lo95 hi95',nih())
