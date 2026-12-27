"""Count a completed selection of mouse RNA files using the locally built executable.
python score_reads.py executable INPUT WORK [SRR_ids...]
By default read all runs in the completed, verified input list.
"""
from pathlib import Path
import sys
import subprocess as sp
from replay import table,W


def count(exe,folder,work,ids):
    panel=work/'panel.tsv'
    if not ids:
        ids=[r['run_or_reference'] for r in table(folder/'inputs.tsv') if r['group']!='reference']
    assert len(ids)==len(set(ids))
    for acc in ids:
        limit=1000000 if acc in W else 0
        path=folder/(acc+'.partial.gz')
        assert path.is_file(),acc
        sp.run([str(exe.resolve()),'count',str(panel),str(path),str(limit),str(work/(acc+'.tsv'))],check=True)


if __name__=='__main__':
    if not __debug__:raise ValueError('Keep assertions enabled')
    count(*map(Path,sys.argv[1:4]),sys.argv[4:])
