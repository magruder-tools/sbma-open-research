"""P59d. Audit the public matrix support for published nucleus counts.
Only mouse tissues. No barcode list or expression matrix is written.
"""
import numpy as np
import pandas as pd
from scipy.io import mmread
import scipy.sparse as sp
import gzip,tarfile,hashlib,re,sys,urllib.request
from pathlib import Path
from threadpoolctl import threadpool_limits
from itertools import permutations
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'muscle'))
import clusters
from acquire import get

geo='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE305nnn/GSE305396/suppl/'
url='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305396&targ=gsm&form=text&view=quick'
ft='GSE305396_08363-CK-all_features.tsv.gz'
ta='GSE305396_RAW.tar'
INPUTS={'snr.txt':(url,'12ecad92f91c73425b519e755278f6204b51a3e736b23eb6ea341828c81560dd'),
        ft:(geo+ft,'afcc5c53a76cc458b5cbe211fd3ee004d80fdd53ca2b37ea33a8142d2e3b2c8d'),
        ta:(geo+ta,'e5baf94e72892259edee8b63f51fc3ab4d316cf5bef798cc90d94c5d1efcc3d3')}
GENES="""Uchl1 Sln Eda2r Aldh3a1 Myog Ankrd1 Map3k14 Nfkb2 Relb
Nfkbia Traf2 Traf3 Eda Edar Tnfrsf12a Tnfrsf1a Rela Nfkb1 Birc2 Birc3 Tnfsf12
Tnfrsf1b Ect2 Slc6a8 Ar Nmrk2 Chrng Chrne Chrna1 Runx1 Scn5a Mymk
Musk Ncam1 Ttn Neb Dmd Tnnt3 Myh4 Myh1 Myh2 Myh7 Acta1 Ckm Lmod2
Col22a1 Lrp4 Prkar1a Ager Myh3 Hspa1a Ppargc1a Atp2a1 Atp2a2 Fbxo32 Trim63
Insr Cd74 Ptprc Pecam1 Pdgfra Mpz Sox10 Pmp22 Pax7 Rgs5 B2m Gapdh 
Rplp0 Hprt Hprt1 Tbp Polr2a Ubc Ppia Actb Malat1 Rn18s""".split()


def check(folder,fetch=False):
    folder.mkdir(exist_ok=True,parents=True)
    for name,(link,sha) in INPUTS.items():
        f=folder/name
        if fetch and not f.exists():
            with urllib.request.urlopen(link,timeout=180) as h:data=h.read()
            assert hashlib.sha256(data).hexdigest()==sha,name
            f.write_bytes(data)
        with f.open('rb') as a:
            assert hashlib.file_digest(a,'sha256').hexdigest()==sha,(name,'Check deposit version')


def matrices(folder):
    check(folder)
    r=(folder/'snr.txt').read_text()
    ann=pd.read_table(folder/ft,header=None,names=['id','gene','assay'])
    assert ann.id.is_unique and ann.assay.eq('Gene Expression').all() and len(ann)==32285
    reg=re.findall(r'\^SAMPLE = (GSM\d+)\n(.*?)(?=\^SAMPLE|\Z)',r,flags=re.S|re.M)
    assert len(reg)==6
    with tarfile.open(folder/ta) as t:
        assert len(t.getnames())==len(set(t.getnames()))==12
        for i,(gsm,meta) in enumerate(reg):
            ref='WT' if i<3 else 'AR113Q'
            expect='wild-type' if i<3 else ref
            assert f'genotype: {expect}\n' in meta and 'tissue: Tibialis anterior\n' in meta
            assert f'!Sample_title = snRNA-{ref}{i%3+1}\n' in meta
            lib=f'08363-CK-{[1,2,3,6,7,8][i]}'
            assert f'Library name: {lib}\n' in meta
            key=gsm+'_'+lib
            b=key+'_barcodes.tsv.gz'
            m=key+'_matrix.mtx.gz'
            assert all('/'+q+'\n' in meta for q in [b,m])
            with gzip.GzipFile(fileobj=t.extractfile(b)) as h:
                codes=h.read().splitlines()
                if i==1:
                    assert len(codes)==8278 and not any(codes[7926:])
                    codes=codes[:7926]
                assert all(codes)
                assert len(codes)==len(set(codes))
            with gzip.GzipFile(fileobj=t.extractfile(m)) as h,threadpool_limits(limits=1):
                x=sp.csc_matrix(mmread(h))
            assert x.shape==(len(ann),len(codes))
            assert x.data.min()>0 and np.issubdtype(x.dtype,np.integer)
            assert x.getnnz(axis=0).min()>0
            yield i,ref,x,ann


def qc(x,ann,minimum=2):
    rows=x.getnnz(axis=1)>=minimum
    y=x[rows].tocsc()
    gene=ann.gene[rows].reset_index(drop=True)
    mito=gene.str.startswith('mt-').to_numpy()
    assert mito.sum()==13
    u=y.sum(axis=0).A1
    f=y.getnnz(axis=0)
    mt=y[mito].sum(axis=0).A1
    assert u.min()>0 and np.array_equal(mt*10<=u,mt/u<=.1)
    return y,gene,pd.DataFrame(dict(umi=u,genes=f,mito=mt,fraction=mt/u))


def counts(folder,cache,out):
    out.mkdir(exist_ok=True,parents=True)
    a=pd.read_excel(get('nuc1',cache))
    assert list(a.iloc[:,0])==[k+'_'+str(j+1) for k in ['WT','113Q'] for j in range(3)]
    need=a['Number of nuclei'].to_numpy()
    assert need.sum()==27216
    table=[]
    for i,ref,x,ann in matrices(folder):
        for minc in [0,2]:
            _,_,d=qc(x,ann,minc)
            m=d.mito*10<=d.umi
            extra=m&(d.genes>=300)&(d.genes<=4000)
            nuc=(m&(d.umi<=a.iloc[i,3])).sum()
            table.append(dict(group=ref,study_index=i%3+1,min_cells=minc,barcodes=len(d),
                    needed=need[i],mt_pass=m.sum(),max_relaxed=extra.sum(),deficit=max(need[i]-m.sum(),0),
                    median_umi_shortfall=max(int(np.ceil(need[i]/2))-nuc,0), 
                    mt_exceed=(~m).mean(),mito_median=d.fraction.median()))
    res=pd.DataFrame(table)
    print(res[res.min_cells==2].round(4).to_string(index=False))
    res.to_csv(out/'qc_counts.csv',index=False,float_format='%.9g')
    for minc in (0,2):
        r=res[res.min_cells==minc]
        for key in ['mt_pass','max_relaxed']:
            cap=r[key].to_numpy()
            debt=np.array([np.maximum(need-np.array(perm),0).sum() for perm in permutations(cap)])
            print(minc,key,'required extras in order / best of 720',debt[0],debt.min())
            assert debt.min()==np.maximum(np.sort(need)-np.sort(cap),0).sum()>0


def marker_bounds(cache,out):
    n,counts,a=clusters.load(cache)
    rows=[]
    for g in GENES:
        sub=a[a.gene==g]
        if sub.empty:continue
        intervals,r=clusters.ranges(sub,n)
        assert r['consistent']
        for k in intervals:
            rows.append(dict(**k,**r))
    r=pd.DataFrame(rows)
    r.to_csv(out/'marker_limits.csv',index=False,float_format='%.9g')
    print(r[r.gene.isin(GENES[:13])][['gene','cluster','n_inside','lo_inside','hi_inside',
             'total_pos_min','total_pos_max','outside_fraction_min']].round(4).to_string(index=False))


if __name__=='__main__':
    folder,cache,out=map(Path,sys.argv[1:4])
    check(folder,'--fetch' in sys.argv)
    counts(folder,cache,out)
    marker_bounds(cache,out)
