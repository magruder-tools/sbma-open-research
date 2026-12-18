"""L10. Keep public Xq12 summary rows locally. Read the full files through gzip CRC."""
from pathlib import Path
import sys,hashlib,gzip,csv,io,requests,concurrent.futures
BASE='https://ckdgen.imbi.uni-freiburg.de/files/Scholz2023/'
TRAITS=['eGFR','UA','BUN','UACR','CKD','MA','Gout']


def get(tag):
    path='CKDGen_ChrX_'+tag+'.csv.gz'
    out=Path(sys.argv[1])/(tag+'.csv')
    sha=out.with_suffix('.sha')
    if out.exists() and sha.exists():
        h,old=sha.read_text().strip().split()
        assert hashlib.sha256(out.read_bytes()).hexdigest()==old
        return
    r=requests.get(BASE+path,timeout=120)
    r.raise_for_status()
    raw=r.content
    h=hashlib.sha256(raw).hexdigest()
    with gzip.open(io.BytesIO(raw),'rt')as f,out.open('w',newline='')as fo:
        data=csv.reader(f)
        header=next(data)
        w=csv.writer(fo)
        w.writerow(header)
        assert header[4]=='position' and header[12]=='effect_allele'
        totals=kept=0
        for row in data:
            totals+=1
            if 64750000<=int(row[4])<=67750000:
                kept+=1
                w.writerow(row)
    assert totals>=1000 and kept>0
    sha.write_text(h+' '+hashlib.sha256(out.read_bytes()).hexdigest()+'\n')
    print(tag,len(raw),totals,kept,h,flush=True)


def run(tag):
    for _ in range(3):
        try:return get(tag)
        except Exception as e:exc=e
    print(tag,'FAILED',str(exc)[:140],flush=True)


if __name__=='__main__':
    Path(sys.argv[1]).mkdir(exist_ok=True,parents=True)
    tags=[k+'_'+s for k in TRAITS for s in ['MALE','FEMALE','ALL']]
    with concurrent.futures.ThreadPoolExecutor(2)as pool:list(pool.map(run,tags))
    assert all((Path(sys.argv[1])/(k+'.sha')).exists()for k in tags)
