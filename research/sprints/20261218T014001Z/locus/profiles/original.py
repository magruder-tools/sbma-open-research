"""Optional full checksum validation on five public Oxford summary files."""
import sys,hashlib,zlib
from sumdata import Oxford,TARGETS
from pathlib import Path

def verify(a,trait):
    source=a.m['traits/qd_ukb_'+trait+'/.zattrs']['source']
    url=a.base.replace('sumstore/','association_statistics/')+source['file']
    want=[b'\t'+v.encode()+b'\t' for v in TARGETS]
    import requests
    full=hashlib.md5()
    dec=zlib.decompressobj(31)
    pending=b''
    hits=[]
    lines=0
    p=0
    n=None
    with requests.Session()as s:
        while n is None or p<n:
            for trial in range(5):
                end=p+([16,8,4,4,2][trial]<<20)-1
                try:
                    with s.get(url,headers={'Range':f'bytes={p}-{end}','Accept-Encoding':'identity'},
                               stream=True,timeout=(12,110)) as r:
                        r.raise_for_status()
                        assert r.status_code==206
                        if n is None:n=int(r.headers['Content-Range'].split('/')[1])
                        end=min(end,n-1)
                        assert r.headers.get('Content-Range')==f'bytes {p}-{end}/{n}'
                        data=r.content
                        assert len(data)==end-p+1
                    break
                except Exception as ex:
                    print('retry',trait,p,type(ex).__name__,flush=True)
                    if trial==4:raise
            full.update(data)
            for off in range(0,len(data),524288):
                raw=data[off:off+524288]
                block=pending
                while raw:
                    if dec.eof:dec=zlib.decompressobj(31)
                    block+=dec.decompress(raw)
                    raw=dec.unused_data
                stop=block.rfind(b'\n')+1
                if p==0 and off==0:
                    assert block.startswith(b'chromosome\tbase_pair_location\teffect_allele\tother_allele')
                pending=block[stop:]
                block=block[:stop]
                if any(t in block for t in want):
                    for j,row in enumerate(block.splitlines(),1):
                        if any(t in row for t in want):
                            hits.append((lines+j,row.decode()))
                lines+=block.count(b'\n')
            p+=len(data)
            print(trait,p,n,flush=True)
    lines+=bool(pending)
    assert lines==source['rows']+1 and dec.eof
    assert full.hexdigest()==source['md5'] and len(hits)==2
    print('verified',trait,full.hexdigest(),lines-1,hits,flush=True)


if __name__=='__main__':
    assert set(sys.argv[2:]) <= {'eda2r','rgma','art3','cst3','Creatinine'}
    for t,names in [('p',['eda2r','art3','cst3','rgma']),('b',['Creatinine'])]:
        cohort=Oxford(t,sys.argv[1])
        for k in names:
            if len(sys.argv)==2 or k in sys.argv[2:]:verify(cohort,k)
