"""Verify public source files or download missing ones. Example: python acquire.py ../cache training meta"""
from pathlib import Path
from urllib.request import Request,urlopen
from hashlib import sha256
from datetime import datetime, timezone
import csv,sys,shutil,time
root=Path(__file__).resolve().parent
def manifest():
 records=[]
 for fn in ('data.csv','age_inputs.csv','contrast_inputs.csv','repeat_inputs.csv','identity_inputs.csv','profile_extras.csv','severity_inputs.csv'):
  if (root/fn).exists():
   with (root/fn).open() as f:records.extend(csv.DictReader(f))
 return records
def get(key,folder):
 record=[r for r in manifest() if r['key']==key]
 assert len(record)==1
 return Path(folder)/record[0]['filename']
def check(records,folder):
 for r in records:
  fn=get(r['key'],folder)
  if not fn.exists():
   out=fn.with_suffix(fn.suffix+'.part')
   for attempt in range(3):
    try:
     req=Request(r['url'],headers={'User-Agent':'Mozilla/5.0 reproducible research'})
     with urlopen(req,timeout=120) as src,out.open('wb') as dest:shutil.copyfileobj(src,dest)
     out.replace(fn);break
    except Exception as e:
     if attempt==2:raise
     print('retry',r['key'],str(e),flush=True);time.sleep(1+attempt*4)
  with fn.open('rb') as f:
   h=sha256()
   for buf in iter(lambda:f.read(1048576),b''):h.update(buf)
  if r['sha256'] and (h.hexdigest()!=r['sha256'] or fn.stat().st_size!=int(r['bytes'])):
   raise ValueError(f"{fn.name} changed. Review before analysis. SHA256 {h.hexdigest()}")
  print(datetime.now(timezone.utc).isoformat(), r['key'], h.hexdigest(), fn.stat().st_size, flush=True)
if __name__=='__main__':
 d=Path(sys.argv[1]);d.mkdir(parents=True,exist_ok=True)
 roles=set(sys.argv[2:])
 check([r for r in manifest() if not roles or r['role'] in roles or r['key'] in roles],d)
