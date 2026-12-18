"""M08b. Reproduce the frozen-panel external check."""
import os
for key in ('OPENBLAS_NUM_THREADS','BLIS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','OMP_NUM_THREADS'):
 os.environ[key]='1'
from pathlib import Path
import sys,tempfile
from acquire import manifest,check
from profile_inputs import source,NEED
import profile_similarity,profile_external
def replay(folder):
 folder.mkdir(parents=True,exist_ok=True)
 refs=[r for r in manifest() if r['role'] in ['identity','extra_profiles'] or r['key'] in NEED]
 assert len(refs)==77+len(NEED)
 check(refs,folder)
 saved=Path(__file__).resolve().parent/'results'
 with tempfile.TemporaryDirectory() as d:
  tmp=Path(d)
  inputs=profile_similarity.make(source(folder))
  profile_external.main(folder,inputs,tmp)
  files=sorted(tmp.glob('external_*.csv'))
  assert len(files)==3
  for path in files:
   assert path.read_bytes()==(saved/path.name).read_bytes(),path.name
   print('matched',path.name,flush=True)
if __name__=='__main__':replay(Path(sys.argv[1]))
