"""P57h. GSE271011, GSE281403, GSE198596 and GSE308816. Mouse skeletal muscle.
Verify matrix dimensions and connect array coordinates using spot barcodes.
"""
import gzip,hashlib,tarfile,io,sys
from pathlib import Path
import pandas as pd
import scipy.sparse as sparse
import numpy as np
import h5py
from scipy.io import mmread
from threadpoolctl import threadpool_limits
FILES={'GSE271011_RAW.tar':'eb67045da9fcbc11ed3dac3615c64d4d54f61af256cdc64f7dfc262211e17f5e',
       'GSM8619941_Crush_3d_filtered_feature_bc_matrix.h5':'26d15ebe582d485583eaaa65e48f48e8902c8436d7ec6055e1078bb09a75d01d',
       'GSM8619942_Crush_30d_filtered_feature_bc_matrix.h5':'b9c2dc5fbb070ea9c984815aa8229e9e05a6bb466f87cf2f028dc34e72f57931'}


FILES.update({
    'GSM5953270_WT_TA_filtered_feature_bc_matrix.h5':'50f09b5e077cdda2b32eb9d1d4b659b91788f9877ab8d7b46954c66a46b87d94',
    'GSM5953271_3_Days_filtered_feature_bc_matrix.h5':'ccbb7a6efd2cf06cce7b6456e719d6ba9c10e6fa3a15017533f9a124cbff811c',
    'GSM5953272_30_Days_filtered_feature_bc_matrix.h5':'115ec1029f359f210800cab1b1973c86fb3c45add9e2a9648e83de226990659e',
    'GSM9253574_A1_1_filtered_feature_bc_matrix.h5':'9ab5423e7df8ea0bf0f7f5b5fefce0751353d9c1635c0f6b3c304a47601cc229',
    'GSM9253574_A1_2_filtered_feature_bc_matrix.h5':'d382f7b5f21b0232eb77e3d7a485ba32f598c62bc7c456521967edb723e37634',
    'GSM9253575_B1_1_filtered_feature_bc_matrix.h5':'c2c2f72f7da4634e060ddc412105b9b8d6b6fc503230fde90af7baf9936bc6b6',
    'GSM9253575_B1_2_filtered_feature_bc_matrix.h5':'b93dec5fc98dec4af2109498b0f077e4f01507e9374c7c03cbfe996e8e4902e8',
    'GSM9253576_C1_1_filtered_feature_bc_matrix.h5':'d19535a39ee3a3f3560ee6a6e401d75c7a5b3521dab7a6e21f0ab2f38a3275a2',
    'GSM9253577_D1_1_filtered_feature_bc_matrix.h5':'66fc8cfa12e3bd14101d6b7a69cbacc14e8c572d00a63bb0667d4b5b0d0be7b1',
    'GSM9253577_D1_2_filtered_feature_bc_matrix.h5':'aaaf2de165831f1074a7b8a32eca39323134d3de40aec991b778add0f1d99a90',
})
LABELS=["Crush3","Crush30","OriginalWT","Original3","Original30",
        "Old1a","Old1b","Old2a","Old2b","Young1a","Young2a","Young2b"]


def fetch(folder):
    """Optional public input download into a user-supplied directory."""
    import urllib.request
    folder.mkdir(parents=True,exist_ok=True)
    for name,sha in FILES.items():
        f=folder/name
        acc=name.split('_')[0]
        kind='samples' if acc.startswith('GSM') else 'series'
        url=f'https://ftp.ncbi.nlm.nih.gov/geo/{kind}/{acc[:-3]}nnn/{acc}/suppl/{name}'
        if not f.exists():
            temp=folder/(name+'.partial')
            with urllib.request.urlopen(url,timeout=120) as response,temp.open('wb') as dest:
                while block:=response.read(1024*1024):dest.write(block)
            with temp.open('rb') as h:assert hashlib.file_digest(h,'sha256').hexdigest()==sha
            temp.rename(f)


def reader(folder):
    for j,(name,sha)in enumerate(FILES.items()):
        f=folder/name
        with open(f,'rb')as h:assert hashlib.file_digest(h,'sha256').hexdigest()==sha
        if not j:
            with tarfile.open(f)as t:
                s=sorted(r.split('_matrix.mtx.gz')[0] for r in t.getnames() if r.endswith('_matrix.mtx.gz'))
                assert len(s)==7
                for k in s:
                    def source(suffix):
                        return io.BytesIO(gzip.decompress(t.extractfile(k+'_'+suffix+'.gz').read()))
                    x=pd.read_table(source('features.tsv'),header=None)
                    b=pd.read_table(source('barcodes.tsv'),header=None)[0]
                    new=k+'_tissue_positions.csv.gz' in t.getnames()
                    p='tissue_positions.csv' if new else 'tissue_positions_list.csv'
                    grid=pd.read_csv(source(p),header=None,index_col=0,skiprows=int(new))
                    assert set(grid.index[grid[1].eq(1)])==set(b)
                    y=grid.loc[b]
                    assert np.all((y[2]-y[3])%2==0)
                    assert y[1].eq(1).all() and y.index.is_unique and not y.duplicated([2,3]).any()
                    with threadpool_limits(limits=1):a=mmread(source('matrix.mtx')).tocsr()
                    assert a.shape==(len(x),len(b))
                    assert np.all(a.data>0)
                    label=k.split('_',3)[-1]
                    yield label,x[1].values,a,y[[2,3]].values
        else:
            with h5py.File(f)as z:
                m=z['matrix']
                x=m['features/name'][:].astype(str)
                shape=tuple(m['shape'][:])
                a=sparse.csc_matrix((m['data'][:],m['indices'][:],m['indptr'][:]),shape=shape).tocsr()
            assert len(x)==shape[0]and a.data.min()>0
            yield LABELS[j-1],x,a,None


def get(keys,symbols,a):
    ids=[]
    for g in keys.split():
        i=np.flatnonzero(symbols==g)
        if len(i)!=1:raise ValueError((g,len(i)))
        ids.append(int(i[0]))
    return np.asarray(a[ids,:].sum(axis=0)).ravel().astype(float)


def overview(folder,out):
    items=[]
    for k,x,a,y in reader(folder):
        info=dict(section=k,spots=a.shape[1],library=int(a.sum()))
        for key in ['Aldh3a1','Ankrd1','Mymk','Myh7','Myh2','Myh4','Eda2r','Chrng','Ckm','Nqo1','Myog','Gadd45a','Ncam1','Myh3']:
            u=get(key,x,a)
            info[key]=int(u.sum())
            info[key+'_spots']=int(sum(u>0))
            info[key+'_cpm']=u.sum()*1e6/a.sum()
            info[key+'_max']=int(max(u))
        items.append(info)
    b=pd.DataFrame(items)
    b.to_csv(out/'overview.csv',index=False,float_format='%.9g')
    print(b[['section','spots','library','Aldh3a1','Aldh3a1_spots','Aldh3a1_max','Aldh3a1_cpm','Ankrd1_cpm',
             'Mymk','Myh7_cpm','Myh2_cpm','Eda2r_cpm','Chrng_cpm','Myog_cpm']].round(2).to_string(index=False))


if __name__=='__main__':overview(*map(Path,sys.argv[1:]))
