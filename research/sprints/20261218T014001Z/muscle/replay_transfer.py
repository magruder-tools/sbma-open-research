"""M06 and M05b mixture extension. Download or verify inputs and compare regenerated files."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
 os.environ[key]='1'
from pathlib import Path
import hashlib,sys,tempfile
import pandas as pd
import transfer,workbooks,stress_transfer,mixture,workbook_plot
from acquire import check,manifest
saved=Path(__file__).resolve().parent/'results'
def main(folder):
 folder.mkdir(exist_ok=True,parents=True)
 keys=set('''annot amir amirnorm amirdata ar45 bmp GSE193539 GSE166655 GSE185977 ena_raw
 ar52 ar26 ar5 GSE305395 dn21 GSE217928 hu GSE240814 bac GSE296707 gc GSE202787 polyq GSE329198'''.split())
 check([r for r in manifest() if r['role']=='transfer' or r['key'] in keys],folder)
 fs=saved/'features.csv'
 assert hashlib.sha256(fs.read_bytes()).hexdigest()=='dfe1cd0e32c9a59ecd448f1ebe743e4523e454d054761ba2f3990514719d5ce1'
 old=pd.read_csv(fs)
 with tempfile.TemporaryDirectory() as temp:
  dest=Path(temp)
  transfer.main(folder,dest,old)
  workbooks.calc(folder,dest,pd.read_csv(dest/'transfer_features.csv'))
  stress_transfer.main(folder,dest,old)
  mixture.main(folder,dest)
  workbook_plot.main(folder,dest)
  outputs=sorted(dest.iterdir())
  assert len(outputs)==14
  for f in outputs:
   assert (saved/f.name).read_bytes()==f.read_bytes(),f.name
   print('matched',f.name,flush=True)
if __name__=='__main__':main(Path(sys.argv[1]))
