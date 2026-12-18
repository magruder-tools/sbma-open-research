"""M09a. Verify earlier inputs and regenerate positional measurements for public mouse R1 prefixes."""
import os
for key in ('OPENBLAS_NUM_THREADS','BLIS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','OMP_NUM_THREADS'):
 os.environ[key]='1'
from pathlib import Path
import tempfile,sys,subprocess
from acquire import manifest,check
from profile_inputs import source,NEED
from profile_similarity import make
import prefix,position_report,position_windows,position_verify
root=Path(__file__).resolve().parent
saved=root/'results'
def match(path):
 assert path.read_bytes()==(saved/path.name).read_bytes(),path.name
 print('matched',path.name,flush=True)
def replay(folder):
 folder.mkdir(parents=True,exist_ok=True)
 keys=NEED+'mrna refgene ena_raw ena_raw701490 ena_raw771642'.split()
 refs=[r for r in manifest() if r['role']=='identity' or r['key'] in keys]
 assert len(refs)==50+len(keys)
 check(refs,folder)
 with tempfile.TemporaryDirectory() as d:
  tmp=Path(d)
  prefix.main(folder,tmp);match(tmp/'read_prefixes.csv')
  prefix.main(folder,tmp,True);match(tmp/'read_controls.csv')
  for width in [31,25]:
   out=tmp/f'pos{width}';out.mkdir()
   exe=tmp/f'position{width}'
   subprocess.run(['g++','-std=c++17','-O3',f'-DWIDTH={width}',str(root/'position.cpp'),'-lz','-o',str(exe)],check=True)
   subprocess.run([str(exe),str(folder),str(tmp/'read_prefixes.csv'),str(tmp/'read_controls.csv'),str(out)],check=True)
  position_report.main(tmp,tmp)
  position_windows.main(folder,tmp/'pos31',make(source(folder)),tmp)
  position_verify.verify(folder,tmp/'pos31',tmp)
  paths=sorted(tmp.glob('position_*.csv'));assert len(paths)==7
  for p in paths:match(p)
if __name__=='__main__':replay(Path(sys.argv[1]))
