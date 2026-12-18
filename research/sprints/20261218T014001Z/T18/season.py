"""T18. Test a single annual harmonic and quantify tolerance to visit-date drift."""
from contrast import *
def coeff(days=365.25):
 c=cos(2*pi*84/days)
 # For three local midpoints Mj=(y[j-1]+y[j+1])/2-y[j], take M1+M3-2c M2.
 return {0:.5,12:-1-c,24:1+2*c,36:-1-c,48:.5}
def check():
 for year in (365.,365.25,366.):
  c=coeff(year)
  phase=np.array(list(c))*7*2*pi/year
  for f in [np.ones(len(c)),phase,np.sin(phase),np.cos(phase)]:assert abs(f @ list(c.values()))<1e-10
  yield [year,*c.values(),*bounds(combine(A,c))]
def jitter():
 c=coeff()
 n,j,lo,hi,se=combine(A,c)
 l95=lo-t.ppf(.975,n-1)*se
 for e in (0.,7.,15.,30.,45.,60.):
  for mode in ('equal_max','cumulative'):
   ds={k:(e if mode=='equal_max' else e*k/12) for k in c}
   # Uniform Lipschitz difference for a unit-amplitude sinusoid at bounded offsets.
   H=sum(abs(x)*2*sin(pi*min(ds[w],365.25/2)/365.25) for w,x in c.items())
   # J induced by a linear drift of one ng/mL per year.
   L=sum(abs(x)*ds[w]/365.25 for w,x in c.items())
   yield [mode,e,H,L,lo/H if H else None,l95/H if H else None,
          max(0.,lo-.2*L)/H if H else None,max(0.,l95-.2*L)/H if H else None]
def alt():
 coeff0=np.array(list(coeff().values()))
 for y in [12,20,24,26,28,36,48,365.25/7,60,78,104]:
  phase=np.arange(5)*12*2*pi/y
  maxj=np.hypot(coeff0 @ np.cos(phase),coeff0 @ np.sin(phase))
  yield [y,maxj,combine(A,coeff())[2]/maxj if maxj>1e-9 else None]
if __name__=='__main__':
 write('annual','year_days c0 c12 c24 c36 c48 n_min J min max max_se lo95 hi95 lo_bonf4 hi_bonf4',check())
 write('date_offsets','rule days harmonic_leak trend_leak required_amplitude_at_min required_amplitude_at_lo95 required_with_trend_point required_with_trend_lo95',jitter())
 write('other_periods','weeks max_J_per_unit_amplitude required_amplitude_at_min',alt())
