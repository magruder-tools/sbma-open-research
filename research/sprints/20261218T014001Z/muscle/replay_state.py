"""M09b/c. Rebuild severity and injury contrasts from pinned mouse matrices."""
import os
for key in ('OPENBLAS_NUM_THREADS','BLIS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','OMP_NUM_THREADS'):
 os.environ[key]='1'
from pathlib import Path
import sys,tempfile
from acquire import manifest,check
from profile_inputs import source,NEED
from profile_similarity import make
from state_inputs import ADDITIONAL,training,heldout
import state_axis,state_challenge,state_profile,state_verify

def replay(folder):
 folder.mkdir(parents=True,exist_ok=True)
 refs=[r for r in manifest() if r['role'] in ['identity','severity'] or r['key'] in NEED+ADDITIONAL]
 assert len(refs)==50+12+len(NEED+ADDITIONAL)
 check(refs,folder)
 saved=Path(__file__).resolve().parent/'results'
 with tempfile.TemporaryDirectory() as d:
  tmp=Path(d)
  cohorts=list(training(folder))
  features=state_axis.write(cohorts,folder,tmp)
  assert (saved/'state_features.csv').read_bytes()==(tmp/'state_features.csv').read_bytes()
  cohorts.extend(heldout(folder))
  state_axis.score(cohorts,features,tmp)
  state_challenge.conventional(cohorts,features,tmp)
  state_challenge.previous(cohorts,tmp)
  inputs=make(source(folder))
  state_profile.main(cohorts,inputs,tmp)
  state_challenge.common(cohorts,inputs,tmp)
  state_verify.check(cohorts,folder,tmp)
  state_verify.previous_check(cohorts,tmp)
  os.environ.setdefault('MPLCONFIGDIR',str(tmp/'mpl'))
  import state_plot
  state_plot.plot(tmp)
  if (tmp/'state_markers.svg').read_bytes()!=(saved/'state_markers.svg').read_bytes():
   print('Plot bytes differ. Check rendering and font versions.')
  files=sorted(tmp.glob('*.csv'))
  assert len(files)==10
  for f in files:
   assert f.read_bytes()==(saved/f.name).read_bytes(),f.name
   print('matched',f.name,flush=True)
if __name__=='__main__':replay(Path(sys.argv[1]))
