"""Regenerate the human tissue aggregate checks and verify all ten tables."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[key]='1'
import sys,tempfile
from pathlib import Path
from acquire import manifest,check
import aging,biopsy,check_age,protein_als

def run(folder):
 check([x for x in manifest() if x['role'] in ['age','agingmeta']],folder)
 source=Path(__file__).resolve().parent/'results'
 with tempfile.TemporaryDirectory() as temp:
  dest=Path(temp);biopsy.main(folder,dest);aging.main(folder,dest)
  check_age.run(folder,dest);protein_als.main(folder,dest)
  outputs=sorted(dest.glob('*.csv'))
  assert len(outputs)==10
  for path in outputs:
   assert path.read_bytes()==(source/path.name).read_bytes(),path.name
   print('matched',path.name)
if __name__=='__main__':run(Path(sys.argv[1]))
