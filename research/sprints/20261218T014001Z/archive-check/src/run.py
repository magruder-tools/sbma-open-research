"""Run all public evidence checks into a separate output directory from this folder."""
from pathlib import Path
import argparse,os,subprocess,sys
ROOT=Path(__file__).resolve().parent
p=argparse.ArgumentParser()
p.add_argument('--inputs',type=Path,default=Path('inputs'))
p.add_argument('--out',type=Path,default=Path('recomputed'))
p.add_argument('--matrix-only',action='store_true')
a=p.parse_args()
a.inputs.mkdir(exist_ok=True,parents=True)
a.out.mkdir(exist_ok=True,parents=True)
env={**os.environ,'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1','PYTHONDONTWRITEBYTECODE':'1','TMPDIR':str(a.inputs.resolve())}
def call(script,*argv):
    print(script,flush=True)
    subprocess.run([sys.executable,'-u',str(ROOT/(script+'.py')),*map(str,argv)],env=env,check=True)
if not __debug__:raise RuntimeError('Run without the Python -O option')
flags=['--inputs',a.inputs,'--out',a.out]
if a.matrix_only:
    from archive import FILES,fetch
    for k in ['36186_S1.xlsx','GSE193539_Raw_gene_counts_matrix.txt.gz','GSE193539_Normalized_gene_counts_matrix.txt.gz']:
        fetch(FILES[k],a.inputs/k)
    for name in ['crosswalk','book_audit']:call(name,*flags)
else:
    for name in ['archive','crosswalk','book_audit','fingerprint','paired_identity','source_links','reporters',
                 'marker_specificity','replication_inputs','replication','control_matrix','comparison_fingerprint','junctions','anchor_sensitivity','summarize']:
        call(name,*flags)
    call('verify',a.out)
