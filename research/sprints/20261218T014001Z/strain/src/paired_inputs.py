"""Reassemble 32 MiB public mouse R1 prefixes from checked 8 MiB ranges."""
from pathlib import Path
import csv,requests,hashlib,time,sys,concurrent.futures as cf
from extension import table,download,root
def extend(cache,run):
    part=8*1024**2
    ranges=[r for r in table('../archive-check/results/replication_ranges.tsv') if r['run']==run]
    ranges=sorted(ranges,key=lambda r:int(r['start_byte']))[:4]
    assert len(ranges)==4
    f=cache/(run+'_R1_extended.gz')
    assert not f.is_symlink()
    if not f.exists():f.write_bytes((cache/(run+'_prefix.gz')).read_bytes()[:part])
    assert f.stat().st_size%part==0
    for i,r in enumerate(ranges):
        start=int(r['start_byte']);end=int(r['end_byte'])
        assert start==part*i and end==start+part-1 and r['url'].startswith('https://ftp.sra.ebi.ac.uk/')
        if f.stat().st_size>end:
            with f.open('rb') as ff:
                ff.seek(start);blob=ff.read(part)
        else:
            assert f.stat().st_size==start
            for j in range(10):
                try:
                    h={'Accept-Encoding':'identity','Range':f'bytes={start}-{end}'}
                    with requests.get(r['url'],headers=h,stream=True,timeout=(30,120)) as response:
                        response.raise_for_status()
                        assert response.status_code==206
                        assert response.headers['Content-Range'].startswith(f'bytes {start}-{end}/')
                        blob=response.content
                    assert len(blob)==part
                    break
                except (requests.RequestException,AssertionError) as e:
                    print(run,i,j,str(e),flush=True)
                    if j==9:raise
                    time.sleep(min(30,2**j))
            assert hashlib.sha256(blob).hexdigest()==r['sha256']
            with f.open('ab') as ff:ff.write(blob)
        assert hashlib.sha256(blob).hexdigest()==r['sha256']
    assert f.stat().st_size==4*part
    print(run,hashlib.sha256(f.read_bytes()).hexdigest(),flush=True)
def run(cache):
    assert cache!=root and root not in cache.parents
    ins=[v for v in table('reads.tsv') if v['GSE']=='193539' and v['block'] in ('first','second')]
    for r in ins:download(r,cache)
    with cf.ThreadPoolExecutor(2) as pool:
        list(pool.map(lambda r:extend(cache,r['run']),[r for r in ins if r['block']=='first']))
if __name__=='__main__':run(Path(sys.argv[1]).resolve())
