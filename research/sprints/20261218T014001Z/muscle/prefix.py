"""M05. Read a bounded prefix of each public mouse RNA run and verify its exact size."""
import csv,hashlib,sys,time
from urllib.request import urlopen,Request
from pathlib import Path
from acquire import get
NBYTES=10*1024*1024
def entries(folder):
 with get('ena_raw',folder).open() as f:
  rows=sorted(csv.DictReader(f,delimiter='\t'),key=lambda r:r['sample_title'])
 assert len(rows)==12
 for i,row in enumerate(rows):
  name=row['run_accession']
  assert name.startswith('SRR175822') and row['library_layout']=='PAIRED'
  url='https://'+row['fastq_ftp'].split(';')[0]
  assert url.startswith('https://ftp.sra.ebi.ac.uk/vol1/fastq/') and url.endswith('/'+name+'_1.fastq.gz')
  group={'WT':'WT','AR100Q':'disease','amiR':'treated'}[row['sample_title'].split()[1]]
  yield dict(run=name,group=group,filename=name+'_prefix.gz',
             bytes=NBYTES,source_bytes=int(row['fastq_bytes'].split(';')[0]),url=url)
def controls(folder):
 for n in ('701490','771642'):
  with get('ena_raw'+n,folder).open() as f:
   rows=sorted(csv.DictReader(f,delimiter='\t'),key=lambda r:r['run_accession'])
  for row in rows:
   key='ar45' if n=='701490' else 'bmp'
   tag=row['sample_title'].split('[')[-1].split('_')[-2]
   if key=='ar45' and tag=='A':continue
   group=key+'_'+{'A':'treated','B':'disease','WT':'WT'}[tag]
   name=row['run_accession'];assert row['library_layout']=='PAIRED'
   url='https://'+row['fastq_ftp'].split(';')[0]
   assert url.startswith('https://ftp.sra.ebi.ac.uk/vol1/fastq/') and url.endswith('/'+name+'_1.fastq.gz')
   yield dict(run=name,group=group,filename=name+'_prefix.gz',bytes=8*1024*1024,source_bytes=int(row['fastq_bytes'].split(';')[0]),url=url)
def main(folder,dest,additional=False):
 out=[]
 for rec in (controls(folder) if additional else entries(folder)):
  nbytes=rec['bytes']
  path=folder/rec['filename']
  if not path.exists():
   for attempt,width in enumerate([nbytes,nbytes,nbytes//2,nbytes//(4 if additional else 5)]):
    try:
     blob=b''
     for begin in range(0,nbytes,width):
      end=begin+width-1
      req=Request(rec['url'],headers={'Range':f'bytes={begin}-{end}','User-Agent':'Mozilla/5.0 research'})
      with urlopen(req,timeout=90) as response:
       assert response.status==206
       assert response.headers['Content-Range']=='bytes %d-%d/%d'%(begin,end,rec['source_bytes'])
       blob+=response.read(width+1)
     assert len(blob)==nbytes and blob[:2]==b'\x1f\x8b'
     path.write_bytes(blob);del blob
     break
    except Exception as exc:
     if attempt==3:raise
     print('retry',rec['run'],str(exc),flush=True);time.sleep(attempt+2)
  assert path.stat().st_size==nbytes
  rec['sha256_prefix']=hashlib.sha256(path.read_bytes()).hexdigest()
  print(rec['run'],rec['sha256_prefix'],flush=True);out.append(rec)
 with (dest/('read_controls.csv' if additional else 'read_prefixes.csv')).open('w') as f:
  w=csv.DictWriter(f,fieldnames=out[0].keys(),lineterminator='\n')
  w.writeheader();w.writerows(out)
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]),'--controls' in sys.argv)
