"""M05. Rerun the RNA, workbook, atlas and bounded read checks."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[key]='1'
from pathlib import Path
import sys,subprocess,tempfile,hashlib
import pandas as pd
import check_rescue,assignment,interventions,atlas,rescue,assays,prefix,aggregate_reads,ar_check,specificity
from acquire import manifest,check
root=Path(__file__).resolve().parent
saved=root/'results'
def compare(file):
 assert file.read_bytes()==(saved/file.name).read_bytes(),file.name
 print('matched',file.name,flush=True)
def compiler(dest,name):
 exe=dest/name
 subprocess.run(['g++','-O3','-std=c++17',str(root/(name+'.cpp')),'-o',str(exe),'-lz'],check=True)
 return exe
def matrices(folder,dest):
 fs=saved/'features.csv'
 assert hashlib.sha256(fs.read_bytes()).hexdigest()=='dfe1cd0e32c9a59ecd448f1ebe743e4523e454d054761ba2f3990514719d5ce1'
 mat=pd.read_csv(fs)
 _,_,_,_,audit,groups=assignment.main(folder,dest,mat)
 assert groups[0].tolist()==[0]*4+[1]*3+[2]*5
 test=audit[audit.scale=='log2']
 assert test.winning_halves.min()==2 and test.validation_rho.min()>.9 and test.direction_match.min()>=.95
 interventions.main(folder,dest,mat)
 rescue.main(folder,dest)
 check_rescue.run(folder,dest)
 assays.main(folder,dest)
 atlas.main(folder,dest)
def reads(folder,dest,controls):
 if not controls:
  prefix.main(folder,dest);compare(dest/'read_prefixes.csv')
  exe=compiler(dest,'identity')
  with (dest/'counts.txt').open('w') as out:
   subprocess.run([str(exe),str(folder),str(dest/'read_prefixes.csv')],stdout=out,check=True)
  aggregate_reads.main(dest/'counts.txt',dest)
  ar_check.main(folder,dest)
 else:
  prefix.main(folder,dest);compare(dest/'read_prefixes.csv')
  prefix.main(folder,dest,True);compare(dest/'read_controls.csv')
  exe=compiler(dest,'ar_specificity')
  specificity.main(folder,dest,exe)
def run(folder,mode):
 check([x for x in manifest() if x['role'] in ['ext','extmeta','audit'] or x['key'] in ['annot','gc','GSE202787']],folder)
 for part in ['tables','reads','species']:
  if mode not in ('all',part):continue
  with tempfile.TemporaryDirectory() as temp:
   dest=Path(temp)
   if part=='tables':matrices(folder,dest)
   else:reads(folder,dest,part=='species')
   files=sorted(dest.glob('*.csv'))
   assert files
   for f in files:compare(f)
if __name__=='__main__':
 mode=sys.argv[2] if len(sys.argv)>2 else 'all'
 assert mode in ['all','tables','reads','species']
 run(Path(sys.argv[1]),mode)
