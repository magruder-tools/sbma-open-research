"""L06f, L10. Require positional coverage around every requested SNV."""
import sys
import numpy as np
import project
import variance
from phase import ranged,lines


def covered(candidates):
    ends={}
    def intervals(loc,offset):
        groups=[]
        for pos in sorted(set(k[0]for k in loc)):
            i=(pos-1)>>14
            a=offset[i-2]
            b=offset[i+5]+1048575
            if groups and a<groups[-1][1] and b-groups[-1][0]<5400000:
                groups[-1][1]=max(groups[-1][1],b)
                groups[-1][3]=pos
            else:groups.append([a,b,pos,pos])
        for a,b,x,y in groups:ends[a]=(x,y)
        assert len(groups)==len(ends)
        return [(a,b)for a,b,_,_ in groups]
    def fetch(sess,a,b):
        if a==0:return ranged(sess,a,b)
        x,y=ends[a]
        for extension in [0,1100000,3300000]:
            buf=ranged(sess,a,b+extension)
            coords=[int(k.split(b'\t',2)[1])for k in lines(buf)if k.startswith(b'X\t')]
            if min(coords)<=x and max(coords)>=y:return buf
        raise RuntimeError('interval coverage')
    orig=project.request_chunks,project.ranged
    try:
        project.request_chunks=intervals
        project.ranged=fetch
        return project.download(candidates)
    finally:
        project.request_chunks,project.ranged=orig


if __name__=='__main__':
    x,y,c,seen=project.prep(*sys.argv[1:])
    h=covered(c)
    project.evaluate(*h,x,y,seen)
    variance.test(*h,x,y,seen)
