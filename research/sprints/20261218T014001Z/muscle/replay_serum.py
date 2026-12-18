"""M07. Verify published figures and tables, then reconstruct and verify aggregate results."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS','OMP_THREAD_LIMIT'):
 os.environ[key]='1'
from pathlib import Path
import sys,tempfile
import numpy as np,pandas as pd
from scipy.stats import beta
from acquire import check,manifest
import serum,serum_psd,serum_certificate,serum_reliability,serum_plot,serum_grip
saved=Path(__file__).resolve().parent/'results'
def verify(dest):
 figures=pd.read_csv(saved.parent/'serum_pairs.csv')
 names,R=serum.unpack(figures)
 s=pd.read_csv(dest/'serum_partial.csv')
 for k in ['ALSFRS-R','Grip','SBMAFRS','modified_QMG']:
  z=s[(s.outcome==k)&(s.measure=='Creatinine')].iloc[0]
  a=R.loc[k]
  corr=np.array([[1.,a.Creatinine,names],[a.Creatinine,1.,a.ALST],[names,a.ALST,1.]])
  prec=np.linalg.inv(corr)
  value=-prec[0,1]/np.sqrt(prec[0,0]*prec[1,1])
  assert abs(value-z.alst_adjusted)<1e-7
 for z in s.itertuples():
  assert abs(beta.sf(z.min_abs_with_rounding**2,.5,(z.n-3)/2)-z.p_upper)<1e-7
 assert np.allclose(s.holm_p_upper.to_numpy(),[min(1,max(p*(s.p_upper>=p).sum() for p in s.p_upper if p<=v)) for v in s.p_upper])
 mat=pd.read_csv(dest/'serum_hypothetical.csv')
 for g,y in mat.groupby('hypothetical_goal'):
  q=y.set_index('variable').drop(columns='hypothetical_goal')
  assert np.min(np.linalg.eigvalsh(q))>1e-4 and np.allclose(q,q.T)
  for p in figures[figures.n==65].itertuples():
   r=q.loc[p.measure,p.outcome]
   assert abs(r-p.r)<.0005001
   pi=serum.two_sided(r,65,0)
   assert (pi<p.p if p.p_type!='=' else abs(pi-p.p)<.0005001)
  idx=['Creatinine',g,'ALST','CysC']
  block=q.loc[idx,idx].to_numpy()
  cov=block[:2,:2]-block[:2,2:]@np.linalg.inv(block[2:,2:])@block[2:,:2]
  corr=cov[0,1]/np.sqrt(np.prod(np.diag(cov)))
  if g=='modified_QMG':assert -.240<corr<-.239
  else:assert abs(corr)<1e-6
 print('Direct inverse-matrix, upper P, Holm, illustrative completion checks passed.')
def main(folder,ocr):
 folder.mkdir(parents=True,exist_ok=True)
 sources=[s for s in manifest() if s['key'] in ['hijikata','hij_fig1']]
 assert len(sources)==2
 check(sources,folder)
 if ocr:
  import serum_ocr
  serum_ocr.main(folder)
 with tempfile.TemporaryDirectory() as temp:
  dest=Path(temp)
  for module in [serum,serum_psd,serum_certificate,serum_reliability,serum_plot,serum_grip]:module.main(folder,dest)
  verify(dest)
  files=sorted(dest.iterdir())
  assert len(files)==12
  for f in files:
   assert (saved/f.name).read_bytes()==f.read_bytes(),f.name
   print('matched',f.name,flush=True)
if __name__=='__main__':main(Path(sys.argv[1]),'--ocr' in sys.argv)
