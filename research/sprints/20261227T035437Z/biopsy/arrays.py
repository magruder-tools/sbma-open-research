"""Verify how many arrays are offered. Read archive directory headers only.
Usage: python arrays.py path/to/GSE122261_series_matrix.txt.gz [output_csv]
"""
from urllib.request import urlopen,Request
from pathlib import Path
from collections import Counter
from urllib.parse import unquote
import csv,hashlib,sys,tarfile,time,gzip

URI='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE122nnn/GSE122261/suppl/GSE122261_RAW.tar'


def block(start):
    end=start+511
    for attempt in range(4):
        try:
            req=Request(URI,headers={'Range':f'bytes={start}-{end}','Accept-Encoding':'identity'})
            with urlopen(req,timeout=80) as f:
                assert f.status==206 and f.headers['Content-Range'].startswith(f'bytes {start}-{end}/')
                n=int(f.headers['Content-Range'].split('/')[-1])
                v=f.read(513)
                assert len(v)==512
                return v,n
        except Exception as exc:
            if attempt==3:raise
            print(str(exc)[:70],file=sys.stderr,flush=True)
            time.sleep(3*(attempt+1))


def read_headers():
    start=0
    size=None
    h=hashlib.sha256()
    items=[]
    for i in range(80):
        v,n=block(start)
        if size is None:size=n
        assert size==n
        h.update(v)
        if not v.strip(b'\x00'):
            assert size-start<=102400
            return items,size,h.hexdigest()
        entry=tarfile.TarInfo.frombuf(v,'utf-8','strict')
        assert entry.isfile() and not entry.name.startswith('/') and entry.size>0
        items.append(Path(entry.name).name)
        start+=512+512*((entry.size+511)//512)
        assert start<size
        print('Headers read',len(items),flush=True)
        time.sleep(2)
    raise ValueError('Unexpected archive format')


def check(path,out):
    with gzip.open(path,'rt') as f:
        meta=[row for row in csv.reader(f,delimiter='\t') if row and
              row[0] in ('!Sample_geo_accession','!Sample_characteristics_ch1','!Sample_supplementary_file')]
    ids,=[q[1:] for q in meta if q[0]=='!Sample_geo_accession']
    paths,=[q[1:] for q in meta if q[0]=='!Sample_supplementary_file']
    groups,=[q[1:] for q in meta if q[1].startswith('pathology:')]
    assert len(ids)==len(paths)==len(groups)==len(set(ids))
    names,size,h=read_headers()
    suffix={Path(unquote(p)).name for p in paths}
    classification=Counter(v.split(': ')[1] for v in groups)
    row=dict(series='GSE122261',matrix=len(ids),ALS=classification['ALS'],healthy=classification['Healthy'],
             SBMA=classification['SBMA'],archive_bytes=size,archive_files=len(names),
             matching_array_names=len(set(names)&suffix),other_names=len(set(names)-suffix),
             ordered_header_sha256=h)
    print(row)
    with out.open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(row),lineterminator='\n')
        w.writeheader()
        w.writerow(row)


if __name__=='__main__':
    if not __debug__:raise ValueError('Keep assertions enabled')
    check(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).parent/'results'/'arrays.csv')
