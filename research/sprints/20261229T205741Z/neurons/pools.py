"""Entire-library feasibility audit. No barcode-level exclusions, cell types, or tests.
Each accession has a single deposited pool per genotype. Ambient RNA and multiplets
can contribute, so no inference about cells or mice follows from these totals.
"""
from common import *
import h5py
PANEL='Uts2 Uts2b Uts2r Calca Calcb Vip Ucn Vgf Gabra2 Chat Slc18a3 Slc5a7 Mnx1 Isl1 Isl2 Rest Ar Stmn2 Prph Nefh Nefl Snap25 Rbfox3 Syp Tubb3 Map2 Elavl3 Gfap Aqp4 Mbp Gad1 Slc17a6'.split()
def run(folder,out):
    f=files(folder,['published306468'])
    rows=[];sums=[]
    md=meta(f,'GSE306468')
    for tag,s in zip(['24Q','97Q'],md['supplementary_file_4'][0]):
        name=s.rsplit('/',1)[-1]
        assert tag in name
        with h5py.File(f[name],'r') as obj:
            m=obj['matrix']
            nr,nc=m['shape'][:]
            assert len(m['barcodes'])==nc and len(m['features/name'])==nr
            s=m['features/name'].asstr()[:];ids=m['features/id'].asstr()[:]
            assert (m['features/feature_type'][:]==b'Gene Expression').all()
            nnz=len(m['data'])
            assert nnz==len(m['indices'])==m['indptr'][-1] and len(m['indptr'])==nc+1
            total=np.zeros(nr,dtype=np.int64);present=total.copy();q=total.copy()
            interest=np.flatnonzero(np.isin(s,PANEL))
            hist={k:np.array([],int) for k in interest}
            selected=np.isin(s,PANEL)
            for i in range(0,nnz,2**20):
                u=m['indices'][i:i+2**20];w=m['data'][i:i+2**20]
                assert (w>0).all() and u.max()<nr and u.min()>=0
                total+=np.bincount(u,weights=w,minlength=nr).astype(np.int64)
                present+=np.bincount(u,minlength=nr)
                np.maximum.at(q,u,w)
                keep=selected[u]
                z=u[keep];v=w[keep]
                for k in interest:hist[k]=np.sort(np.r_[hist[k],v[z==k]])[-10:]
            sums.append(dict(tag=tag,barcodes=nc,features=nr,entries=nnz,total=total.sum(),
                 found=(total>0).sum(),mean_entries=nnz/nc,mean_umi=total.sum()/nc))
            for gene in PANEL:
                r=dict(tag=tag,gene=gene,matches=(s==gene).sum())
                if r['matches']==1:
                    k,=np.flatnonzero(s==gene)
                    r.update(id=ids[k],umi=total[k],nonzero_entries=present[k],peak_entry=q[k],top5=hist[k][-5:].sum(),top10=hist[k].sum(),
                             per_million=1.e6*total[k]/total.sum())
                rows.append(r)
    write(out,'pool_qc',sums);write(out,'pool_totals',rows)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable checks')
    run(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else HERE/'results')
