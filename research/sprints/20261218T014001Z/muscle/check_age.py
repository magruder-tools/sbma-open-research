"""Independently stream four human count matrices and check six TNNT2 contrasts."""
import csv,gzip,math,re,statistics as st
from array import array
from acquire import get
from pathlib import Path
import sys

def metadata(f):
 out={}
 for line in f.read_text().splitlines():
  if line.startswith('!Sample_title = '):
   name=line.split(' = ')[-1];val={};out[name]=val
  if line.startswith('!Sample_characteristics_ch1 = '):
   key,value=line.split(' = ',1)[1].split(': ',1)
   val[key.lower()]=value
 return out

def check(k,folder,dest,tests):
 sources=metadata(get('GSE'+str(k),folder))
 with gzip.open(get('ages'+str(k),folder),'rt') as f:
  rows=csv.reader(f,delimiter=',' if k in (164471,167186) else '\t')
  header=next(rows)
  used=[];groups=[];ags=[]
  for i,tag in enumerate(header):
   if i==0 or (k==242202 and i<3):continue
   if k==164471:
    if not tag.endswith('_COUNT'):continue
    info=sources[tag[:-6]];age=float(info['age'])
    assert int(tag.split('_')[1][3:])//10==age//10
    group='older' if age>=60 else 'younger' if age<40 else 'unused'
   elif k==144304:
    name=next(t for t in sources if t.split('_')[0]==tag.split('_')[0])
    info=sources[name];group=name.split('_')[-1]
   elif k==167186:
    info=sources[tag];group=info['group']
    if group=='UNCLASSIFIED':continue
   elif k==242202:
    info=sources[tag];group=tag.split('_')[0]
   if info.get('gender',info.get('sex','m'))[0].lower()!='m':group='unused'
   groups.append(group);ags.append(float(info['age']));used.append(i)
  ratios=[array('d') for _ in used];target=None
  for row in rows:
   if k==144304 and row[0][:4]!='ENSG':continue
   nums=[float(row[i]) for i in used]
   if row[0] in ['TNNT2','ENSG00000118194','ENSG00000118194.18']:
    assert target is None;target=nums
   if min(nums)>0:
    logs=list(map(math.log2,nums));center=st.fmean(logs)
    for ar,v in zip(ratios,logs):ar.append(v-center)
  assert target is not None
 v=[math.log2(y/2**st.median(a)+.5) for y,a in zip(target,ratios)]
 for r in tests:
  def vec(z,j):return [x for x,label in zip(z,groups) if label==r[j]]
  for z,metric in [(v,'delta'),(ags,'age_difference')]:
   a,b=vec(z,'group'),vec(z,'reference')
   assert (len(a),len(b))==(int(r['n1']),int(r['n2']))
   assert math.isclose(st.fmean(a)-st.fmean(b),float(r[metric]),abs_tol=1e-6,rel_tol=0)
  print('checked',k,r['group'],r['reference'])
def run(folder,dest):
 with (dest/'age_contrasts.csv').open() as f:tests=[r for r in csv.DictReader(f) if r['metric']=='TNNT2']
 assert len(tests)==6
 for k in [164471,144304,167186,242202]:
  check(k,folder,dest,[r for r in tests if int(r['gse'])==k])
if __name__=='__main__':run(Path(sys.argv[1]),Path(sys.argv[2]))
