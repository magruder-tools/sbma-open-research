"""Independent check of multiplicities on chromosome files and the newer PAR record.
Tests the two historical sex-chromosome coordinates with an alternate index and search.
"""
from pathlib import Path
import gzip,io,hashlib,sys
import numpy as np
import pandas as pd
import ahocorasick,requests
from genome_map import words,URL,FILE,rev
from source import checked,save

def run(glia,ind,work,out):
    names,_,h,_=words(glia,ind)
    data=np.load(Path(work)/'word_counts.npz')
    assert str(data['wordsha'])==h
    a=ahocorasick.Automaton()
    for i,w in enumerate(names):
        a.add_word(w,i);a.add_word(rev(w),i)
    a.make_automaton()
    seen=[]
    for key,total,size in [('BR001762',711770,700018),('X',49381343,171031299),('Y',26655672,91744698)]:
        if key.startswith('BR'):
            b=checked(ind,'BR001762.fa').read_bytes()
            url='https://www.ebi.ac.uk/ena/browser/api/fasta/BR001762'
            f=b
        else:
            url=URL.replace('primary_assembly','chromosome.'+key)
            chunks=[];step=4<<20
            for i in range(0,total,step):
                end=min(total,i+step)-1
                x=requests.get(url,headers={'Range':f'bytes={i}-{end}','Accept-Encoding':'identity'},timeout=(16,90))
                x.raise_for_status()
                assert x.headers['Content-Range']==f'bytes {i}-{end}/{total}'
                chunks.append(x.content)
            b=b''.join(chunks)
            f=gzip.decompress(b)
        assert len(b)==total and f.count(b'>')==1
        title,_,s=f.partition(b'\n')
        assert key in title.decode()
        s=s.replace(b'\n',b'').replace(b'\r',b'').decode().upper()
        assert len(s)==size
        p=np.zeros((len(names),2),int)
        positions=np.full_like(p,-1)
        for i,j in a.iter(s):
            z=i-29
            if key=='X':first=169685199<=z<=170020000
            elif key=='Y':first=z>=90745845
            else:first=z<=114682
            p[j,int(not first)]+=1
            if first:
                if positions[j,0]<0:positions[j,0]=z
                positions[j,1]=z
        tab={'X':data['ref'][:,:2],'Y':data['ref'][:,2:4],'BR001762':data['br'][:,:2]}[key]
        assert np.array_equal(tab,p)
        if key!='Y':assert np.array_equal(data['x_bounds' if key=='X' else 'br_bounds'],positions)
        seen.append(dict(name=key,url=url,bytes=total,sha256=hashlib.sha256(b).hexdigest(),
                bases=len(s),indices=len(names),matches=p.sum(),unequal_counts=(p!=tab).sum()))
        print(key,p.sum(),flush=True)
        del b,f,s
    save(out,'genome_verify',seen)
if __name__=='__main__':run(*sys.argv[1:])
