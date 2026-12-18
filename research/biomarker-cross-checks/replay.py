"""Rebuild public outputs without changing the inputs. Python 3.12 with assertions enabled."""
from pathlib import Path
import hashlib, tempfile, sys, subprocess, shutil
import pandas as pd
p=Path(__file__).resolve().parent
if not __debug__:raise RuntimeError('Enable assertions')
with tempfile.TemporaryDirectory() as t:
 w=Path(t);(w/'inputs').mkdir();(w/'results').mkdir()
 for f in p.glob('*.py'):shutil.copy(f,w/f.name)
 def run(s,*args):
  for name in s.split():
   print('Running',name,flush=True)
   subprocess.run([sys.executable,w/(name+'.py'),*args],cwd=w,check=True)
 run('clinical')
 if len(sys.argv)>1:
  raw=Path(sys.argv[1]).resolve()
  for r in pd.read_csv(p/'SOURCES.csv').fillna('').itertuples():
   if r.sha256:
    with (raw/r.filename).open('rb') as fh:assert hashlib.file_digest(fh,'sha256').hexdigest()==r.sha256,r.filename
  run('extract extract_blood extract_followup check_isoforms markers summarize_nuclei check_mito',raw)
  iso=pd.read_csv(w/'inputs/isoform_map.csv')
  assert len(iso)==12 and iso.aa.count()==9 and sorted(set(iso.exact_match)&{'A1','A2','A3'})==['A1','A3']
  run('blood molecular nuclei followup')
  m=pd.read_csv(w/'results/mouse_screen.csv')
  m[m.Protein.isin(['Eda2r','Tnfrsf12a','Fas','Rgma','Il10'])].to_csv(w/'results/mouse_selected.csv',index=False)
  files=list((p/'results').glob('*.csv'))
 else:files=[p/'results'/f.name for f in (w/'results').glob('*.csv')]
 for f in files:
  pd.testing.assert_frame_equal(pd.read_csv(f),pd.read_csv(w/'results'/f.name),check_dtype=False,rtol=1e-7,atol=1e-10,obj=f.name)
 print('PASS',len(files),'tables. Source replay:',len(sys.argv)>1)
