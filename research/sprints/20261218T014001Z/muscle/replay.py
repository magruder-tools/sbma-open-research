"""Regenerate all primary tables and byte-compare them, without writing into the repository."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[key]='1'
import sys,subprocess,tempfile
from pathlib import Path
from acquire import manifest,check
from train import derive,ot
import score,qc,source_tables,recheck,sensitivity
def run(folder):
 check([x for x in manifest() if x['role'] in ['training','meta','test','control']],folder)
 source=Path(__file__).resolve().parent/'results'
 with tempfile.TemporaryDirectory() as temp:
  dest=Path(temp)
  features,r=derive(folder);ot(dest/'features.csv',features);ot(dest/'selection.csv',r)
  qc.main(folder,dest);score.main(folder,dest);sensitivity.main(folder,dest)
  source_tables.main(folder,dest);recheck.verify(folder,dest)
  for path in sorted(dest.glob('*.csv')):
   assert path.read_bytes()==(source/path.name).read_bytes(),path.name
   print('matched',path.name)
if __name__=='__main__':run(Path(sys.argv[1]))
