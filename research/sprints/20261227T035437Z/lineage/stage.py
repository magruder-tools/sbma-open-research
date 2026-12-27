"""Fetch bounded prefixes from public mouse libraries. No raw sequence is included.
Run: python stage.py references/ [prior_strain_folder] [parallel_downloads=1].
The reference folder holds two Ensembl cDNA files and compressed prefixes.
"""
from pathlib import Path
import sys
import csv
from concurrent.futures import ThreadPoolExecutor
from urllib.request import urlopen,Request
from datetime import datetime,timezone
import hashlib
import time
import re

M=2**20
# Sizes fixed before discovery. First mates or single-end only.
CAP={'W':112,'MN1':160,'NSC34':96,'N2a':96,'A/J':112,'hippo_A/J':80,
     'C57BL/6J':48,'D':32,'T':32,'B6_neurons':48,'MN1_secondary':48}


def manifest(old):
    def read(name):
        with (old/name).open() as f:
            return list(csv.DictReader(f,delimiter='\t'))
    refs=[r for r in read('reference.tsv') if 'cdna.all.fa.gz' in r['file']]
    assert len(refs)==2
    data=[r for r in read('reads.tsv') if r['block']=='first' and r['group'] in CAP]
    data.sort(key=lambda r:list(CAP).index(r['group']))
    assert len({r['run'] for r in data})==len(data)
    return refs,data


def fetch(r,folder):
    block=8*M
    prefix='run' in r
    tag=r.get('run',r['file'])
    path=folder/(tag+'.partial.gz' if prefix else tag)
    length=CAP[r['group']]*M if prefix else int(r['bytes'])
    if prefix and path.exists() and path.stat().st_size<length and path.stat().st_size%block:
        raise ValueError('Unexpected non-block boundary for '+tag)
    if not path.exists() or path.stat().st_size<length:
        temp=folder/(path.name+'.part')
        if not temp.exists() and path.exists() and prefix:
            path.rename(temp)
        with temp.open('r+b' if temp.exists() else 'wb') as f:
            start=temp.stat().st_size//block*block if prefix else 0
            for i in range(start,length,block if prefix else length):
                end=min(length,i+block if prefix else length)
                headers={'Accept-Encoding':'identity','User-Agent':'Public secondary analysis/1.0'}
                if prefix:headers['Range']=f'bytes={i}-{end-1}'
                for tr in range(4):
                    try:
                        with urlopen(Request(r['url'],headers=headers),timeout=150) as h:
                            if prefix:
                                s=h.headers['Content-Range']
                                if h.status!=206 or not s.startswith(f'bytes {i}-{end-1}/'):
                                    raise IOError(f'{tag} wrong range {s}')
                            chunk=h.read(end-i+1)
                            if len(chunk)!=end-i:raise IOError('wrong size')
                        f.seek(i)
                        f.write(chunk)
                        f.truncate()
                        f.flush()
                        break
                    except Exception as exc:
                        if tr==3:raise
                        print(tag,'retry',i,str(exc)[:110],flush=True)
                        time.sleep(3+4*tr)
        temp.rename(path)
    assert path.stat().st_size==length
    with path.open('rb') as f:
        assert hashlib.sha256(f.read(int(r['bytes']))).hexdigest()==r['sha256'],tag
    with path.open('rb') as f:
        digest=hashlib.file_digest(f,'sha256').hexdigest()
    return [tag,r.get('group','reference'),length,digest,r['url']]


def main(folder,old,workers):
    refs,data=manifest(old)
    folder.mkdir(exist_ok=True,parents=True)
    def one(r):
        try:
            row=fetch(r,folder)
            print(datetime.now(timezone.utc).isoformat()[:19], *row[:3],flush=True)
            return row
        except Exception as exc:
            print('Unavailable',r['file'],type(exc).__name__,str(exc)[:145],flush=True)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        records=list(pool.map(one,refs+data))
    with (folder/'inputs.tsv').open('w') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(['run_or_reference','group','bytes','sha256','url'])
        w.writerows(r for r in records if r)
    assert all(records),'Review unavailable sources and rerun to resume'


if __name__=='__main__':
    if not __debug__:raise ValueError('Keep assertions enabled')
    here=Path(__file__).resolve()
    main(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else here.parents[2]/'20261218T014001Z'/'strain',
         int(sys.argv[3]) if len(sys.argv)>3 else 1)
