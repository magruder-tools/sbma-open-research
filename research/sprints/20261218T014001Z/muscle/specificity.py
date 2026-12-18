"""Secondary AR and BMP7 species check. No read sequences, per-read IDs or variants emitted."""
import gzip,re,sys,io,math,subprocess
from collections import Counter
from pathlib import Path
import pandas as pd,numpy as np
from train import ot
from ar_check import ar,rev
from prefix import entries,controls
from acquire import get
def index(folder,exe):
 a=ar(folder,'human')
 text=get('human_bmp',folder).read_text()
 assert 'VERSION     NM_001719.3' in text and '520..1815' in text
 b=re.sub('[^acgt]','',text.split('ORIGIN')[-1]).upper().encode()[519:1815]
 v=subprocess.run([str(exe),str(folder)],input=a+b'\n'+b+b'\n',stdout=subprocess.PIPE,check=True)
 table={};excluded=set()
 for line in v.stdout.splitlines():
  code,start=map(int,line.split())
  z=(a,b)[code][start:start+75];assert len(z)==75
  H=-sum(q/75*math.log2(q/75) for q in Counter(z).values())
  if H<1.65 or len(set(z[j:j+3] for j in range(73)))<22:continue
  if any(seq in z for seq in [b'CAG'*3,b'GCC'*3,b'GGC'*3]):continue
  for orient,w in [('+',z),('-',rev(z))]:
   if w in table:excluded.add(w)
   table[w]=(('AR','BMP7')[code],orient,start)
 for z in excluded:del table[z]
 return table
def calculate(folder,exe):
 table=index(folder,exe);out=[]
 for rec in [*entries(folder),*controls(folder)]:
  ct=Counter();positions={'AR':[],'BMP7':[]}
  with gzip.open(folder/rec['filename'],'rb') as f:
   for _ in range(100000):
    v=f.readline();seq=f.readline().rstrip();plus=f.readline();qual=f.readline()
    assert v.startswith(b'@'+rec['run'].encode()) and len(seq)==151 and len(qual.rstrip())==151 and plus.startswith(b'+')
    for j in range(0,77,4):
     matched=table.get(seq[j:j+75])
     if matched:
      gene,orient,start=matched
      ct[gene]+=1;ct[gene+orient]+=1
      positions[gene].append(start-j if orient=='+' else start+j-76)
      break
  for gene,pos in positions.items():
   out.append(dict(group=rec['group'],gene=gene,hits=ct[gene],antisense=ct[gene+'-'],sense=ct[gene+'+'],
                   unique_starts=len(set(pos)),span=max(pos)-min(pos) if pos else 0))
 return pd.DataFrame(out)
def main(folder,dest,exe):
 tab=calculate(folder,exe);out=[]
 for (group,gene),g in tab.groupby(['group','gene']):
  out.append(dict(group=group,gene=gene,n=len(g),prefix_reads=len(g)*100000,hits=g.hits.sum(),
                  n_positive=(g.hits>0).sum(),lowest=g.hits.min(),highest=g.hits.max(),antisense=g.antisense.sum(),
                  sense=g.sense.sum(),unique_starts_summed=g.unique_starts.sum(),n_libraries_span_ge150=(g.span>=150).sum()))
 ot(dest/'specificity.csv',pd.DataFrame(out))
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]),Path(sys.argv[3]))
