"""Figure S3. Verify a single DOCX source and all aggregate results."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
 os.environ[key]='1'
from pathlib import Path
import sys,tempfile
from acquire import check,manifest
import figure_s3,s3_check,s3_plot
saved=Path(__file__).resolve().parent/'results'
def main(folder):
 folder.mkdir(parents=True,exist_ok=True)
 records=[r for r in manifest() if r['key']=='hijikata']
 assert len(records)==1
 check(records,folder)
 with tempfile.TemporaryDirectory() as temp:
  dest=Path(temp)
  figure_s3.main(folder,dest);s3_check.main(folder,dest);s3_plot.main(folder,dest)
  files=sorted(dest.iterdir())
  assert len(files)==4
  for f in files:
   assert (saved/f.name).read_bytes()==f.read_bytes(),f.name
   print('matched',f.name,flush=True)
if __name__=='__main__':main(Path(sys.argv[1]))
