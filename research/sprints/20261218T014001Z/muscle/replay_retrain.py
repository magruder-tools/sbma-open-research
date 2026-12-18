"""M02 and M03 training and table checks."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
 os.environ[key]='1'
from pathlib import Path
import hashlib,sys,tempfile
import pandas as pd
from acquire import check,manifest
import retrain,cistrome,clusters
saved=Path(__file__).resolve().parent/'results'
def main(folder):
 folder.mkdir(parents=True,exist_ok=True)
 keys=set('arko dn mddn annot ar52 ar26 ar5 GSE305395 dn21 GSE217928 GSE296707 bac gc GSE202787 GSE329198 polyq indarko GSE152756 orx dht GSE299080'.split())
 records=[r for r in manifest() if r['role'] in ('cluster','perturb') or r['key'] in keys]
 assert len(records)==len(keys)+4
 check(records,folder)
 fs=saved/'features.csv'
 assert hashlib.sha256(fs.read_bytes()).hexdigest()=='dfe1cd0e32c9a59ecd448f1ebe743e4523e454d054761ba2f3990514719d5ce1'
 old=pd.read_csv(fs)
 with tempfile.TemporaryDirectory() as temp:
  dest=Path(temp)
  retrain.main(folder,dest,old)
  cistrome.main(folder,dest)
  clusters.main(folder,dest,old)
  files=sorted(dest.glob('*.csv'))
  assert len(files)==9
  for f in files:
   assert (saved/f.name).read_bytes()==f.read_bytes(),f.name
   print('matched',f.name,flush=True)
if __name__=='__main__':main(Path(sys.argv[1]))
