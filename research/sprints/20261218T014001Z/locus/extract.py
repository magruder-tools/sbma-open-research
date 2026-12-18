"""Stream public summary files, verify full compressed MD5 and keep only requested assay rows locally."""
import argparse,hashlib,zlib,re,gzip
from pathlib import Path
import requests
SOURCES={'olink':(584878717,'3805d63404d2e55f0694e90737485c3d',b'OID21451'),
         'soma':(728834320,'55a1881db5ca990b1bcf620478f8315e',b'seq.3083.71')}


def read(name,cache,block=16*1024*1024,extra=None):
    count,digest,token=SOURCES[name]
    file=name+'_cis_trans_pQTL_combined.tsv.gz'
    urls=['https://zenodo.org/api/records/17642645/files/'+file+'/content',
          'https://zenodo.org/records/17642645/files/'+file+'?download=1',
          'https://zenodo.org/records/17642645/files/'+file]
    cache=Path(cache)
    cache.mkdir(parents=True,exist_ok=True)
    out=cache/(name+'.subset.tsv.gz')
    temp=out.with_suffix('.partial')
    h=hashlib.md5()
    z=zlib.decompressobj(31)
    pending=b''
    hits=lines=begin=0
    motifs=[b'\t'+token+b'_']+[b'\t'+x.encode()+b'_' for x in extra or []]
    pick=re.compile(b'|'.join(re.escape(m) for m in motifs))
    with requests.Session() as session,gzip.open(temp,'wb') as f:
        while begin<count:
            for attempt in range(6):
                url=urls[attempt%3]
                end=min(count,begin+(block if attempt<3 else 2**21))-1
                try:
                    with session.get(url,headers={'Range':f'bytes={begin}-{end}','Accept-Encoding':'identity'},
                                     timeout=(18,100),stream=True) as r:
                        r.raise_for_status()
                        assert r.status_code==206 and r.headers.get('Content-Range')==f'bytes {begin}-{end}/{count}'
                        data=r.content
                        assert len(data)==end-begin+1
                        break
                except Exception as ex:
                    print(begin,type(ex).__name__,str(ex)[:100],flush=True)
                    if attempt==5:raise
            h.update(data)
            for off in range(0,len(data),524288):
                raw=data[off:off+524288]
                decoded=b''
                while raw:
                    if z.eof:z=zlib.decompressobj(31)
                    decoded+=z.decompress(raw)
                    raw=z.unused_data
                chunk=pending+decoded
                if off==0 and begin==0:
                    header,chunk=chunk.split(b'\n',1)
                    assert header.startswith(b'chromosome\tbase_pair_location\t')
                    f.write(header+b'\n')
                ix=chunk.rfind(b'\n')+1
                pending=chunk[ix:]
                chunk=chunk[:ix]
                lines+=chunk.count(b'\n')
                for match in pick.finditer(chunk):
                    line=chunk[chunk.rfind(b'\n',0,match.start())+1:chunk.index(b'\n',match.end())]
                    f.write(line+b'\n')
                    hits+=1
            begin+=len(data)
            print(name,begin,count,lines,hits,flush=True)
        if pending:
            lines+=1
            if pick.search(pending):
                f.write(pending+b'\n')
                hits+=1
        assert h.hexdigest()==digest and hits>0 and z.eof
    temp.replace(out)
    print('verified',name,digest,lines,hits,flush=True)


if __name__=='__main__':
    arg=argparse.ArgumentParser()
    arg.add_argument('platform',choices=SOURCES)
    arg.add_argument('local_directory')
    arg.add_argument('--extra',nargs='*')
    arg.add_argument('--mb',type=int,default=16)
    o=arg.parse_args()
    read(o.platform,o.local_directory,block=o.mb*1024*1024,extra=o.extra)
