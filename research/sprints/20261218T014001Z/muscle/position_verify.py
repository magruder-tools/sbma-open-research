"""M09a. Independent Python string audit of terminal reads. No sequences are output."""
from pathlib import Path
import gzip,csv,sys
from collections import defaultdict
import pandas as pd,numpy as np
from acquire import get
def records(folder):
 with gzip.open(get('mrna',folder),'rb') as f:
  name=None;chunks=[]
  for b in f:
   if b.startswith(b'>'):
    if name is not None:yield name,b''.join(chunks).upper()
    name=b.split()[0][1:].decode();chunks=[]
   else:chunks.append(b.strip())
  if name is not None:yield name,b''.join(chunks).upper()
def verify(folder,source,dest):
 with gzip.open(get('refgene',folder),'rt') as f:
  names=defaultdict(set)
  for row in csv.reader(f,delimiter='\t'):names[row[1]].add(row[12])
 coding={key:next(iter(g)) for key,g in names.items() if len(g)==1 and key.startswith('NM_')}
 panel=set(pd.read_csv(dest/'position_panel.csv').symbol)
 trans=bytes.maketrans(b'ACGT',b'TGCA')
 keys={}
 def update(s,v):
  if s in keys and keys[s]!=v:keys[s]=None
  else:keys[s]=v
 # Start from all terminal coding windows in the panel, independent of read observations.
 for name,tx in records(folder):
  gene=coding.get(name)
  if gene not in panel or len(tx)<1200:continue
  for pos in range(len(tx)-615,len(tx)-30):
   s=tx[pos:pos+31]
   if any(s.count(c)>24 for c in (b'A',b'C',b'G',b'T')) or set(s)-set(b'ACGT'):continue
   update(s,(gene,0));update(s.translate(trans)[::-1],(gene,1))
 # Exclude words also found at incompatible reference sites.
 for name,tx in records(folder):
  gene=coding.get(name)
  for i in range(len(tx)-30):
   s=tx[i:i+31]
   if s not in keys:continue
   valid=len(tx)>=1200 and i>=len(tx)-615 and keys[s]==(gene,0)
   if not valid:
    # The opposite word occurs only in observed reads, not the expected transcript orientation.
    keys[s]=None;keys[s.translate(trans)[::-1]]=None
 target=pd.read_csv(source/'windows.tsv',sep='\t')
 target=target[(target.width==600)&target.group.isin(['disease','treated'])&target.gene.isin(panel)]
 table=target.pivot(index='run',columns='gene',values='right').reindex(columns=sorted(panel),fill_value=0).fillna(0)
 assert table.shape==(8,100)
 # Count both explicit strings in R1. Retain exact agreement at every library and gene.
 verified=0
 for run in table.index:
  z=defaultdict(int)
  with gzip.open(folder/(run+'_prefix.gz'),'rb') as f:
   for i in range(100000):
    assert next(f).startswith(('@'+run).encode())
    s=next(f).strip();next(f);next(f)
    assert len(s)==151
    hit=keys.get(s[60:91])
    if hit:z[hit[0]]+=1
  for g in panel:assert z[g]==table.at[run,g],(run,g,z[g],table.at[run,g])
  verified+=sum(z.values())
 print('Independent Python check passed for 800 count cells and',verified,'terminal anchor hits.',flush=True)
if __name__=='__main__':verify(*(Path(v) for v in sys.argv[1:4]))
