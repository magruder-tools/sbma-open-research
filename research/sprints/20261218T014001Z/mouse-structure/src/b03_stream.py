"""Optional low-disk GEO access for b03_prepare --stream.

Read only HDF5 regions needed in this analysis. Validate endpoint byte ranges,
cache chunks as individual gzip files and resume interrupted downloads.
"""
from pathlib import Path
import gzip, io, os, time, urllib.request

class Ranges(io.RawIOBase):
    block_size=1024**2
    def __init__(self,root,url,length):
        self.url=url
        self.length=length
        self.pos=0
        self.path=Path(root)/('GSE264689_'+str(self.block_size))
        self.path.mkdir(exist_ok=True)
        self.cache={}
    def tell(self):return self.pos
    def seekable(self):return True
    def readable(self):return True
    def seek(self,offset,whence=0):
        if whence not in (0,1,2):raise ValueError('Unrecognized whence')
        pos=offset+[0,self.pos,self.length][whence]
        if pos<0:raise ValueError('Negative read offset')
        self.pos=pos
        return self.pos
    def file(self,k):return self.path/f'{k:05d}'
    def cached(self,k):return self.file(k).exists() or self.file(k).with_suffix('.gz').exists()
    def fetch(self,k):
        # Coalesce adjacent missing blocks without requesting more than six MiB at once.
        n=self.block_size
        stop=k+1
        while stop<k+6 and stop*n<self.length and not self.cached(stop):stop+=1
        a=k*n
        b=min(stop*n,self.length)-1
        req=urllib.request.Request(self.url,headers={'Range':f'bytes={a}-{b}','Accept-Encoding':'identity'})
        for i in range(4):
            try:
                with urllib.request.urlopen(req,timeout=60) as r:
                    if r.status!=206 or r.headers['content-range']!=f'bytes {a}-{b}/{self.length}':
                        raise ValueError('Server did not return a valid byte range. Supply the complete GEO file.')
                    data=r.read()
                    if len(data)!=b-a+1:raise OSError('Partial response')
                break
            except OSError:
                if i==3:raise
                time.sleep(2**i)
        for j in range(k,stop):
            part=data[(j-k)*n:(j-k+1)*n]
            f=self.file(j).with_suffix('.gz')
            temp=f.with_suffix('.tmp'+str(os.getpid()))
            temp.write_bytes(gzip.compress(part,compresslevel=1,mtime=0))
            temp.replace(f)
        print('Cached GEO byte interval',a,b,flush=True)
    def block(self,k):
        if k not in self.cache:
            if not self.cached(k):self.fetch(k)
            f=self.file(k)
            data=f.read_bytes() if f.exists() else gzip.decompress(f.with_suffix('.gz').read_bytes())
            if len(data)!=min(self.block_size,self.length-k*self.block_size):raise ValueError('Corrupt block')
            if len(self.cache)>32:self.cache.pop(next(iter(self.cache)))
            self.cache[k]=data
        return self.cache[k]
    def readinto(self,buf):
        end=min(self.length,self.pos+len(buf))
        written=0
        while self.pos<end:
            k,offset=divmod(self.pos,self.block_size)
            n=min(self.block_size-offset,end-self.pos)
            buf[written:written+n]=self.block(k)[offset:offset+n]
            written+=n
            self.pos+=n
        return written
