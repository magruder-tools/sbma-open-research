"""Run the B03/B04 pipeline from public inputs. Keep the shipped aggregate results intact."""
from pathlib import Path
import argparse,os,subprocess,sys
ROOT=Path(__file__).resolve().parent
q=argparse.ArgumentParser()
q.add_argument('--inputs',type=Path,default=Path('inputs'))
q.add_argument('--out',type=Path,default=Path('recomputed'))
q.add_argument('--stream',action='store_true',help='Fetch selected HDF5 byte ranges instead of the full 3 GB file')
a=q.parse_args()
env={**os.environ,'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1','MKL_NUM_THREADS':'1','PYTHONDONTWRITEBYTECODE':'1'}
def run(name,extra):
    print(name,flush=True)
    subprocess.run([sys.executable,'-u',str(ROOT/(name+'.py')),*map(str,extra)],check=True,env=env)
if not __debug__:raise RuntimeError('Run without the Python -O flag.')
for script in ['b03_prepare','b03_runs','b03_yield','b03_composition','b04','b03_core','b03_balance','b03_mock','b03_axes','b03_imputation',
                 'b03_occupancy','b03_abundance','b03_holdout','b03_projection','b03_influence','b03_scale']:
    flags=['--inputs',a.inputs,'--out',a.out]
    if script=='b03_prepare' and a.stream:flags+=['--stream']
    run(script,flags)
run('b03_check',[a.out])
