"""Replay helpers. Only aggregate results are saved."""
import sys, csv, hashlib, urllib.request, math
import fitz
import numpy as np
from pathlib import Path

HERE=Path(__file__).resolve().parent
if not __debug__:raise RuntimeError('Enable assertions to check inputs')
def inputs():
    if len(sys.argv)!=3:raise SystemExit('Use: python3 SCRIPT.py PDF_CACHE OUTPUT_DIR')
    root,out=map(Path,sys.argv[1:])
    root.mkdir(parents=True,exist_ok=True)
    out.mkdir(parents=True,exist_ok=True)
    return root,out

def article(root,pid):
    name='PMC'+str(pid)+'.pdf'
    with (HERE/'sources.tsv').open() as f:
        info,=[row for row in csv.DictReader(f,delimiter='\t') if row['file']==name]
    p=root/name
    if p.exists():raw=p.read_bytes()
    else:
        with urllib.request.urlopen(info['url'],timeout=120) as f:raw=f.read(int(info['bytes'])+1)
    assert len(raw)==int(info['bytes']) and hashlib.sha256(raw).hexdigest()==info['sha256'],name
    if not p.exists():
        with p.open('xb') as f:f.write(raw)
    return fitz.open('pdf',raw)

def save(out,stem,rows):
    def fmt(x):
        if isinstance(x,(float,np.floating)):
            return format(x,'.10g') if math.isfinite(x) else ''
        return str(x)
    with (out/(stem+'.csv')).open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader()
        for r in rows:w.writerow({k:fmt(v) for k,v in r.items()})

def signp(a,b):
    """Two-sided paired sign / exact McNemar, ties excluded."""
    n=int(a+b)
    return min(1.0,2*sum(math.comb(n,i) for i in range(int(min(a,b))+1))/2**n)
