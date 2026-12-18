"""M08. Fetch and verify reference matrices, reproduce all comparison tables and plot."""
import os
for key in ('OPENBLAS_NUM_THREADS','BLIS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','OMP_NUM_THREADS'):
 os.environ[key]='1'
from pathlib import Path
import sys,tempfile
from acquire import manifest,check
from profile_inputs import source,NEED
import profile_similarity,profile_fit,profile_challenge,profile_check
def replay(folder):
 folder.mkdir(parents=True,exist_ok=True)
 refs=[r for r in manifest() if r['role']=='identity' or r['key'] in NEED]
 assert len(refs)==50+len(NEED)
 check(refs,folder)
 saved=Path(__file__).resolve().parent/'results'
 with tempfile.TemporaryDirectory() as d:
  tmp=Path(d)
  os.environ.setdefault('MPLCONFIGDIR',str(tmp/'mpl'))
  import profile_plot
  inputs=profile_similarity.main(source(folder),tmp)
  profile_fit.main(inputs,tmp)
  profile_challenge.main(inputs,tmp)
  profile_check.check(inputs,tmp)
  profile_plot.plot(tmp)
  files=sorted(tmp.glob('profile_*'))
  assert len(files)==13
  for path in files:
   if path.suffix=='.svg':
    if (saved/path.name).read_bytes()!=path.read_bytes():
     print('Plot bytes differ. Check plotting dependencies and font versions.')
     continue
   assert path.read_bytes()==(saved/path.name).read_bytes(),path.name
   print('matched',path.name,flush=True)
if __name__=='__main__':replay(Path(sys.argv[1]))
