"""B03. Import corrected, un-imputed UMI counts and verify animal mapping from S1.
Source H5AD can be read by path or through an h5py-compatible binary stream.
The default download is ~3.0 GB. The derived sparse cache uses ~0.45 GB more.
"""
from common import *
import h5py
from scipy import sparse
URL='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE264nnn/GSE264689/suppl/GSE264689_230926_ctype.h5ad'
H5NAME=URL.rsplit('/',1)[-1]
SIZE=3002884324
def meta(h,a):
    df={}
    for col in ['batch','ctype','genotype','timepoint','neuronal','n_genes_by_counts','total_counts',
                'pct_counts_mt','pct_counts_in_top_50_genes','doublet_score','latent_RT_efficiency']:
        v=h['obs/'+col]
        if isinstance(v,h5py.Group):
            codes=v['codes'][:];assert codes.min()>=0
            val=v['categories'][:].astype(str)[codes]
        else:val=v[:]
        df[col]=val
    d=pd.DataFrame(df)
    d['code']=pd.Series(h['obs/barcode'][:].astype(str)).str.extract(r'^([ACGT]{16})',expand=False)
    assert not d.code.isna().any()
    pairs={'34-2':'4534','56-2':'4556','68-2':'4568'}
    d['mouse']=d.batch.replace(pairs)
    d['group']=(d.timepoint+'_'+d.genotype).replace({'ASO_ASO':'52_ASO','26wk_AR':'26_M','52wk_AR':'52_M',
                                                    '26wk_WT':'26_W','52wk_WT':'52_W'})
    d['type']=d.neuronal.replace({'OL1':'OL','OL2':'OL','OL3':'OL','COP':'OPC',
                                  'VE_Lhx2+Lhx9':'VE_Lhx2','MI_Slc6a5':'MI_Gad2'})
    s=pd.read_excel(source(a,'s010.xlsx'),header=3).iloc[:18]
    s['sample ID']=s['sample ID'].astype(int).astype(str)
    v=s.set_index('sample ID').iloc[:,4:]
    tab=pd.crosstab(d.mouse,d.type)
    assert set(tab.index)==set(v.index) and set(tab.columns)==set(v.columns)
    assert (v-tab).abs().to_numpy().sum()==0
    assert len(d)==75870 and tab.shape==(18,28) and tab['MN_Chat'].sum()==205
    assert (d.groupby('mouse').group.nunique()==1).all()
    labels=s.set_index('sample ID')
    groups=labels['age (weeks)'].astype(int).astype(str)+'_'+labels.genotype.replace({'WT':'W','AR113Q':'M','AR113Q ASO':'ASO'})
    assert (d.groupby('mouse').group.first().sort_index()==groups.sort_index()).all()
    assert d.batch.nunique()==21
    write(a,'B03_repeat_libraries',[dict(animal=parent,library_2=extra,n1=int((d.batch==parent).sum()),
            n2=int((d.batch==extra).sum()),barcode_overlap=len(set(d.code[d.batch==parent])&set(d.code[d.batch==extra])))
            for extra,parent in pairs.items()])
    return d.drop(columns='code')

def prepare(a,file):
    p=a.inputs/'b03';p.mkdir(exist_ok=True)
    with h5py.File(file,'r') as h:
        d=meta(h,a)
        genes=h['var/gene_name'][:].astype(str)
        np.save(p/'genes.npy',genes)
        ambient={k:h['var/'+k][:] for k in h['var'] if k.startswith('ambient_expression-')}
        np.savez_compressed(p/'ambient.npz',**ambient)
        mat=h['layers/counts'];ptr=mat['indptr'][:]
        assert tuple(mat.attrs['shape'])==(len(d),len(genes))==(75870,27406)
        assert ptr[-1]==172392792
        hashes={k: hashlib.sha256() for k in ['indices','data']}
        digest={'gene_order_utf8_sha256':hashlib.sha256(('\n'.join(genes)+'\n').encode()).hexdigest(),
                'indptr_int32_le_sha256':hashlib.sha256(ptr.astype('<i4').tobytes()).hexdigest()}
        d['corrected_umi']=0
        for i in range(0,len(d),5000):
            stop=min(len(d),i+5000);sl=slice(ptr[i],ptr[stop])
            vals=mat['data'][sl].astype('<i4');idx=mat['indices'][sl].astype('<i4')
            hashes['data'].update(vals.tobytes());hashes['indices'].update(idx.tobytes())
            x=sparse.csr_matrix((vals,idx,ptr[i:stop+1]-ptr[i]),shape=(stop-i,len(genes)))
            d.loc[i:stop-1,'corrected_umi']=np.asarray(x.sum(axis=1)).ravel()
            for name,r in d.iloc[i:stop].groupby('type'):
                sparse.save_npz(p/f'{name}_{i:05d}.npz',x[r.index.values-i])
            print('Prepared rows',i,stop,flush=True)
        digest.update({k+'_int32_le_sha256':v.hexdigest() for k,v in hashes.items()})
        digest['obs_animal_type_order_sha256']=hashlib.sha256(d[['batch','mouse','group','type']].to_csv(index=False).encode()).hexdigest()
        savejson(a,'B03_input_digests',digest)
        d.to_csv(p/'obs.tsv.gz',sep='\t',index=False)
        qc=[]
        for label,r in d.groupby(['mouse','group']):
            for c in ['all','MN_Chat']:
                sel=r if c=='all' else r[r.type==c]
                qc.append(dict(animal=label[0],group=label[1],subset=c,
                          nuclei=len(sel),libraries=r.batch.nunique(),
                          total_UMI=sel.corrected_umi.sum(),median_UMI=sel.corrected_umi.median(),
                          median_genes=sel.n_genes_by_counts.median(),median_pct_top50=sel.pct_counts_in_top_50_genes.median(),
                          median_doublet_score=sel.doublet_score.median(),median_latent_RT=sel.latent_RT_efficiency.median()))
        write(a,'B03_mouse_qc',qc)
        write(a,'B03_cell_counts',pd.crosstab(d.type,d.group).reset_index())
        write(a,'B03_library_qc',d.groupby(['batch','mouse','group']).agg(nuclei=('corrected_umi','size'),
                 median_umi=('corrected_umi','median'),median_genes=('n_genes_by_counts','median'),
                 median_latent_RT=('latent_RT_efficiency','median')).reset_index())

def main(a):
    f=a.inputs/H5NAME
    if a.stream and not f.exists():
        from b03_stream import Ranges
        with Ranges(a.inputs,URL,SIZE) as stream:prepare(a,stream)
        return
    if not f.exists():
        print('Downloading public GEO file (3.0 GB).',flush=True)
        with urllib.request.urlopen(URL,timeout=900) as r,f.with_suffix('.partial').open('wb') as w:
            shutil.copyfileobj(r,w,length=4*1024**2)
        f.with_suffix('.partial').replace(f)
    if f.stat().st_size!=SIZE:raise ValueError('Check the published H5AD version and content length')
    prepare(a,f)

if __name__=='__main__':
    main(args(lambda parser:parser.add_argument('--stream',action='store_true',
        help='Read only required HDF5 regions from GEO and cache compressed blocks.')))
