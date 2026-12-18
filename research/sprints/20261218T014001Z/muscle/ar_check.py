"""M05b limited forensic check for canonical AR RNA in the same mouse read prefixes."""
from pathlib import Path
from collections import Counter
import math,re,sys,gzip,csv
import pandas as pd
from acquire import get
from train import ot
from prefix import entries
def ar(folder,organism):
 v=get(organism+'_ar',folder).read_text()
 acc={'human':'NM_000044.6','mouse':'NM_013476.4'}[organism]
 assert 'VERSION     '+acc in v
 match=re.search(r'\n     CDS +([0-9]+)\.\.([0-9]+)\n',v)
 start,end=map(int,match.groups())
 seq=re.sub('[^acgt]','',v.split('ORIGIN')[-1]).upper().encode()
 return seq[start-1:end]
complement=bytes.maketrans(b'ATCG',b'TAGC')
def rev(s):return s.translate(complement)[::-1]
def distinct(x,y,k):
 # Require dispersed nucleotide composition and no 20-base central match
 # to the other species. The result is an RNA check, not a genotype call.
 center=k//2
 d={}
 for j in range(len(x)-k+1):
  a=x[j:j+k]
  cs=a[center-10:center+10]
  if cs in y or rev(cs) in y:continue
  H=-sum(z/k*math.log2(z/k) for z in Counter(a).values())
  if H<1.65 or b'CAGCAGCAG' in a or b'GCCGCCGCC' in a:continue
  d[a]=j;d[rev(a)]=j
 return d
def main(folder,dest):
 x=ar(folder,'human');y=ar(folder,'mouse')
 k=51;h=distinct(x,y,k);m=distinct(y,x,k)
 assert not set(h)&set(m)
 out=[]
 for rec in entries(folder):
  counts=Counter();starts={'mouse':set(),'human':set()}
  with gzip.open(folder/rec['filename'],'rb') as f:
   for _ in range(100000):
    header=f.readline();v=f.readline().rstrip();skip=f.readline();quality=f.readline()
    assert len(v)==151 and len(quality.rstrip())==151 and skip.startswith(b'+')
    found={}
    for offset in range(0,101,10):
     z=v[offset:offset+k]
     if z in h:found['human']=h[z]
     if z in m:found['mouse']=m[z]
    if len(found)==1:
     who,j=next(iter(found.items()))
     counts[who]+=1;starts[who].add(j)
    if len(found)>1:counts['ambiguous']+=1
  out.append(dict(group=rec['group'],human=counts['human'],mouse=counts['mouse'],
       ambiguous=counts['ambiguous'],human_starts=len(starts['human']),mouse_starts=len(starts['mouse'])))
 f=pd.DataFrame(out);rows=[]
 for k,z in f.groupby('group'):
  rows.append(dict(group=k,reads=len(z)*100000,human_hits=z.human.sum(),mouse_hits=z.mouse.sum(),ambiguous=z.ambiguous.sum(),
    libraries_human=(z.human>0).sum(),libraries_mouse=(z.mouse>0).sum(),
    unique_human_starts_summed=z.human_starts.sum(),unique_mouse_starts_summed=z.mouse_starts.sum()))
 ot(dest/'ar_identity.csv',pd.DataFrame(rows))
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))
