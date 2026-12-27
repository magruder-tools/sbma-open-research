"""Re-use known byte digests for genome and background variation checks.
python reference.py INPUT [OLD_STRAIN]
"""
from pathlib import Path
import csv,time,sys,hashlib
from urllib.request import urlopen,Request

DNA={'file':'Mus_musculus.GRCm38.dna.primary_assembly.fa.gz','bytes':805984352,
     'sha256':'285bc481d583ab65b13d91853bf743acf950710afb3302264a4b4f116b6049c1',
     'url':'https://ftp.ensembl.org/pub/release-102/fasta/mus_musculus/dna/Mus_musculus.GRCm38.dna.primary_assembly.fa.gz'}


def fetch(folder,r):
    p=folder/r['file']
    part=folder/(p.name+'.partial')
    n=int(r['bytes'])
    if not p.exists():
        with part.open('ab') as out:
            while out.tell()<n:
                start=out.tell()
                for attempt in range(8):
                    size=8388608 if attempt<4 else 2097152
                    stop=min(start+size,n)
                    h={'Range':f'bytes={start}-{stop-1}','Accept-Encoding':'identity'}
                    try:
                        with urlopen(Request(r['url'],headers=h),timeout=150) as f:
                            assert f.status==206 and f.headers['Content-Range']==f'bytes {start}-{stop-1}/{n}'
                            data=f.read(stop-start+1)
                            assert len(data)==stop-start
                        out.write(data)
                        out.flush()
                        if start%67108864==0:print(p.name,stop,n,flush=True)
                        break
                    except Exception as exc:
                        if attempt==7:raise
                        print('Retry',p.name,start,repr(exc)[:135],flush=True)
                        time.sleep(min(2**attempt,32))
        assert part.stat().st_size==n
        part.rename(p)
    with p.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==r['sha256'],p.name
    print(p.name,n,'verified',flush=True)


if __name__=='__main__':
    if not __debug__:raise ValueError('Do not skip checks')
    folder=Path(sys.argv[1])
    folder.mkdir(exist_ok=True,parents=True)
    old=Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).resolve().parents[2]/'20261218T014001Z'/'strain'
    with (old/'reference.tsv').open() as f:
        variants=[r for r in csv.DictReader(f,delimiter='\t') if r['file'].endswith('vcf.gz')]
    assert len(variants)==2
    for item in [DNA]+variants:fetch(folder,item)
