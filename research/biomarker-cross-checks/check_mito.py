"""Independent streaming check. No marker or genotype assumptions. Usage: python check_mito.py RAW_DIRECTORY."""
import sys, gzip, tarfile, csv, hashlib
from pathlib import Path
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
root=Path(__file__).resolve().parent
raw=Path(sys.argv[1])
F=gzip.open(raw/'sn_features.gz','rt').read().splitlines()
idx={i for i,s in enumerate(F,1) if s.split('\t')[1].startswith('mt-')}
idx2={i for i,s in enumerate(F,1) if s.split('\t')[1]=='Eda2r'}
assert len(idx)==13 and len(idx2)==1
def scan(f):
 with tarfile.open(raw/'sn_raw.tar','r') as tar:
  bc=gzip.decompress(tar.extractfile(f.replace('matrix.mtx','barcodes.tsv')).read()).splitlines()
  with gzip.GzipFile(fileobj=tar.extractfile(f)) as fh:
   for line in fh:
    if not line.startswith(b'%'):break
   n,c,k=map(int,line.split()); assert n==len(F)
   assert bc[:c]==sorted(set(bc[:c])) and all(bc[:c]) and not any(bc[c:])
   totals=[0]*c;mt=[0]*c;eda=[0]*c;rows=0
   for l in fh:
    i,j,v=map(int,l.split())
    assert 1<=i<=n and 1<=j<=c and v>0
    totals[j-1]+=v
    if i in idx:mt[j-1]+=v
    if i in idx2:eda[j-1]+=v
    rows+=1
   assert rows==k and min(totals)>0
   count=sum(m*10<=t for m,t in zip(mt,totals))
   return [f.split('_')[0],n,c,k,len(bc)-c,sum(totals),sum(eda),sum(v>0 for v in eda),count,c-count,sum(m*10==t for m,t in zip(mt,totals)),sum(m*100<=11*t for m,t in zip(mt,totals)),sum(m*100<=12*t for m,t in zip(mt,totals)),sum(m*100<=15*t for m,t in zip(mt,totals))]
if __name__=='__main__':
 with tarfile.open(raw/'sn_raw.tar','r') as ar:
  names=sorted(x for x in ar.getnames() if x.endswith('mtx.gz'))
 with ProcessPoolExecutor(3) as pool,open(root/'inputs/nucleus_ceiling.csv','w') as fp:
  w=csv.writer(fp);w.writerow('gsm features columns entries padded_blank_lines umi eda2r_umi eda2r_detected max_keep_10 excluded_10 exactly10 max_keep_11 max_keep_12 max_keep_15'.split())
  w.writerows(pool.map(scan,names))
