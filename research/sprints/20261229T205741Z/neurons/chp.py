"""Read only the specific classic ExpressionStat v12 absolute-result format.
Field layout per Bioconductor affxparser, src/fusion/file/CHPFileData.cpp, 1.87.0.
Unknown formats, relative comparisons or mismatched inputs fail closed.
"""
from common import *
from probe_identity import annotation,GENES
import struct
from scipy.spatial import cKDTree
from scipy.stats import spearmanr

def parse(b,cel):
    assert b.startswith(b'GeneChip Sequence File') and struct.unpack_from('<i',b,22)[0]==12
    j=26;txt=[]
    for _ in range(4):
        n=struct.unpack_from('<i',b,j)[0]
        assert 0<n<10000
        txt.append(b[j+4:j+4+n]);j+=4+n
    assert txt[:2]==[b'ExpressionStat',b'5.0']
    rows,cols,n,m,qc=struct.unpack_from('<5i',b,j)
    assert (rows,cols,n,m)==(1002,1002,45101,45101)
    j+=20
    ids,counts,types,unused=np.frombuffer(b,dtype='<i4',count=n*4,offset=j).reshape(4,n)
    assert set(types)=={3}
    j+=16*n
    assert b[j:j+10]==b'Mouse430_2'
    assert b[j+256:j+512].split(b'\0')[0].lower().endswith(cel.lower().encode())
    j+=512
    j+=4+struct.unpack_from('<i',b,j)[0]
    # 7 int fields, three float fields, one int call, 52 bytes per pair, 4-byte comparison flag.
    pos=j+np.cumsum(48+52*counts,dtype='int64')
    assert pos[-1]<=len(b) and counts.sum()==496468  # ignore trailing non-expression data
    words=np.frombuffer(b,dtype='<i4',offset=j,count=(pos[-1]-j)//4)
    p=(np.r_[j,pos[:-1]]-j)//4
    assert np.array_equal(words[p],counts) and not np.any(words[(pos-j)//4-1])
    used=words[p+1];pv=words.view('<f4')[p+7];signal=words.view('<f4')[p+9];call=words[p+10]
    assert np.all((pv>=0)&(pv<=1)) and np.isfinite(signal).all() and np.isin(call,[0,1,2,3]).all()
    return signal,pv,call,used,counts

def parts(f):
    ids=meta(f,'GSE39865')
    tags=ids['description'][0]
    m,x=shared.table(f,'GSE39865')
    assert tags==[k+s+'-'+str(i) for k in ['24','97'] for s in 'PEA' for i in range(1,4)]+['WP','WE','WA']
    assert len(x)==45101 and np.isfinite(x.to_numpy()).all()
    return tags,m,x,ids

def run(folder,out):
    f=files(folder,['GSE39865','GPL1261'])
    tags,m,x,ids=parts(f)
    cels,chps=[[k.rsplit('/',1)[-1] for k in a] for a in ids['supplementary_file']]
    hits=[]
    with tarfile.open(f['GSE39865_RAW.tar']) as a:
        assert sorted(cels+chps)==sorted(w.name for w in a)
        for t,s,cel,chp in zip(tags,m.index,cels,chps):
            assert cel.startswith(s+'_') and chp.startswith(s+'_')
            with gzip.open(a.extractfile(chp)) as g:b=g.read()
            z=parse(b,cel.split('_',1)[1][:-3])
            hits.append(z)
    arr,pv,call,used,count=[np.stack(k,axis=1).astype(float) for k in zip(*hits)]
    assert (count==count[:,0:1]).all()
    # Infer per-array scaling without assuming probe ordering. Then recover row indices using signal vectors.
    a=x.to_numpy();u=np.sort(a,axis=0);v=np.sort(arr,axis=0)
    print('quantile',np.quantile(u/v,[0,.05,.5,.95,1],axis=0)[:,0],flush=True)
    scale=np.median(u/v,axis=0)
    r=arr*scale
    assert np.min(r)>0 and np.min(a)>0
    # Only the first six signals are used to choose the closest row, the other 15 for checking.
    distances,neighbors=cKDTree(np.log(r[:,:6])).query(np.log(a[:,:6]),k=2)
    index=neighbors[:,0]
    err=np.max(np.abs(r[index]/a-1),axis=1)
    print('mapping',len(set(index)),np.quantile(err,[.5,.9,.99,1]),flush=True)
    names=annotation(f)
    target=[k for k in x.index if names.get(k) in GENES]
    qc=[];rows=[]
    for i,tag in enumerate(tags):
        qc.append(dict(sample=m.index[i],tag=tag,scaling=scale[i],n=len(a),
                  mapped=len(set(index)),matched=(np.abs(r[index,i]/a[:,i]-1)<1.e-5).sum(),
                  rho=spearmanr(r[index,i],a[:,i]).statistic,median_error=np.median(abs(r[index,i]/a[:,i]-1)),
                  maximum_error=np.max(abs(r[index,i]/a[:,i]-1)),unscaled_min=arr[:,i].min(),
                  n_present=(call[:,i]==0).sum(),n_marginal=(call[:,i]==1).sum(),n_absent=(call[:,i]==2).sum()))
        for k in target:
            t=x.index.get_loc(k);j=index[t]
            assert err[t]<1.e-5 and distances[t,1]>distances[t,0]*10,(k,err[t],distances[t])
            rows.append(dict(probe=k,gene=names[k],tag=tag,sample=m.index[i],value=a[t,i],chp_row=j,
                     raw=arr[j,i],p_detection=pv[j,i],det='PMAN'[int(call[j,i])],pairs=int(count[j,i]),
                     used=int(used[j,i]),max_relative_error=err[t],separation=distances[t,1]))
    write(out,'mouse_chp_qc',qc)
    write(out,'mouse_calls',rows)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable checks')
    run(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else HERE/'results')
