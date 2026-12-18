"""P63i,j. Check coverage coordinates before trusting mouse RNA trends.
Exon integrals are a sensitivity to gene assignment, not reconstructed reads.
"""
from pathlib import Path
import io,time,re,gzip,sys,requests,hashlib
import pandas as pd
import numpy as np
from scipy.stats import spearmanr
GEO={
  "GSE253469.txt": [
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE253469&targ=gsm&form=text&view=quick",
    "b22ade39f698e6717cddc0eecbf98e75bf9dadfe263586635f8f138e06484829"
  ],
  "GSE253469_mice_muscle_Balbc_GLR_RNA_seq_rpkm.txt.gz": [
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE253nnn/GSE253469/suppl/GSE253469_mice_muscle_Balbc_GLR_RNA_seq_rpkm.txt.gz",
    "2013fae9645aabe7980b935b1067e9d902c7587f843e64c845d96a9322031cd9"
  ],
  "GSE253469_mice_muscle_C57_LR_RNA_seq_rpkm.txt.gz": [
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE253nnn/GSE253469/suppl/GSE253469_mice_muscle_C57_LR_RNA_seq_rpkm.txt.gz",
    "269efee24a66404cf55d96c1e62f1e4201c45d21b174f6355657a1360ef88037"
  ]
}
REF={
'mm9.gz':('https://hgdownload.soe.ucsc.edu/goldenPath/mm9/database/refGene.txt.gz',
 '7eb239607afa72581e1eebb9c90156e8d83d871953118357b93d39df88208ac4'),
'mm10.gz':('https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/refGene.txt.gz',
 'fab8ea8282ea60cf6d9bd17ac3ef2c91bbf3abd47c3ca7c0054b3196a7276fa1')}
HASH=[
    'e6a38b1bdb66c9ada15f3462269ddcc642ed5c2a13842a0556350b4663c5339a',
    '0830fc8c01a8633be24bfef3487de0a6315b9b1cd9e892dac09a654c0d3dd1f6',
    '11832be2874d153cdb3c9ffb5e3869b34290eb2787a67a8ac2ec4a31806d8efd',
    'be7de3d7df1c167ec347f3045d71ea819f375772691fe052cefe450a1c3d1cfa',
    '71d239a608b0b5d45e9c30557a04fcdd3ab81685a3e18046a9a11de8ae111a54',
    '2ce8d2a38e3cd63ca2a5bdfebe552050ba741f94b1b120e5884bbba74fdfa9fc',
    '67741c36cb86955dd4dea273db8be6b8a86dfe94a92289fd3d47f99ce042d753',
    '4ac0b7927756026d2f37cf353df8153bb5e5efddd3c48fbf629e6006b24d2d55',
    '48fa7ba9f4dc6919ffbd75191e397f16b7cd43ebbf410df582a63fe1e9558b4d',
    '3ab3efcb10548fe906617d0d67ed9c7b881c3a72728360321b2941855ae05656',
    '8c2be224a458acf865136065287e5a458f87f761fdd5b66d052ecb6e88a07b45',
    '35d67f594e0b9a7c874f1e4c9822ed06b7b73ef079c8e3c6e3612692ef45985c',
]
TARGETS='Sln Pln Atp2a1 Atp2a2 Chrng Gapdh Hprt Ppia Acta1 Ttn Ckm Uchl1 Aldh3a1 Eda2r Myog Myh1 Myh2 Myh4 Myh7 Casq1 Casq2'.split()


def get(url):
    if not url.endswith('.bedGraph.gz'):
        with requests.get(url,timeout=180) as response:
            response.raise_for_status()
            return response.content
    # Large track servers may return a temporary error on an entire
    # download. Request verified contiguous ranges, honoring a full reply.
    cursor=0
    result=[]
    while True:
        for tries in range(6):
            chunk=8*1024**2 if tries<3 else 4*1024**2
            with requests.get(url,headers={'Range':f'bytes={cursor}-{cursor+chunk-1}'},timeout=120) as response:
                if response.status_code in (429,502,503,504) and tries<5:
                    time.sleep(2**tries)
                    continue
                response.raise_for_status()
                if response.status_code==200:return response.content
                assert response.status_code==206
                a,b,length=map(int,re.fullmatch(r'bytes (\d+)-(\d+)/(\d+)',response.headers['Content-Range']).groups())
                assert a==cursor and b-a+1==len(response.content)
                result.append(response.content);cursor=b+1
                break
        if cursor==length:return b''.join(result)
        assert cursor<length


def init(d,fetch,tracks=True):
    d.mkdir(exist_ok=True,parents=True)
    for name,(url,sha) in {**GEO,**(REF if tracks else {})}.items():
        p=d/name
        if fetch and not p.exists():
            data=get(url)
            assert hashlib.sha256(data).hexdigest()==sha
            p.write_bytes(data)
        assert hashlib.sha256(p.read_bytes()).hexdigest()==sha


def data(d):
    meta=(d/'GSE253469.txt').read_text()
    blocks=re.findall(r'^\^SAMPLE = (GSM\d+)\n(.*?)(?=^\^SAMPLE|\Z)',meta,re.S|re.M)
    assert len(blocks)==12
    urls={};key=[]
    for i,(gsm,s) in enumerate(blocks):
        strain='C57' if i<6 else 'Balbc'
        arm='L' if i%6<3 else 'R'
        tag=re.search(r'!Sample_description = ([BC]G[LR]\dA)\n',s)[1]
        assert tag.startswith(strain[0]+'G'+arm)
        assert ('left leg muscles (Healthy)' if arm=='L' else 'right leg muscles (Muscle atrophy)') in s
        assert 'Two weeks after surgery, the gastrocnemius muscle' in s
        assert 'GRCm38/mm10' in s
        url=re.search(r'!Sample_supplementary_file_1 = ftp://(ftp.ncbi.nlm.nih.gov/geo/samples/\S+\.bedGraph.gz)',s)[1]
        assert gsm in url and f'{strain}_G{arm}{i%3+1}' in url
        urls[tag]='https://'+url
        key.append(tag)
    rows=[]
    for strain in ['C57','Balbc']:
        f=d/next(k for k in GEO if strain in k)
        a=pd.read_table(f)
        assert 'rna mm9' in a.columns[0] and len(a)==25094
        a.columns=['tx','chrom','start','end','strand','length','copies','annot']+[s.split('/')[1] for s in a.columns[8:]]
        a.index=a.annot.str.split('|',regex=False).str[0]
        assert a.index.is_unique and set(TARGETS)<=set(a.index)
        rows.append(a)
    a,b=rows
    assert set(a.index)==set(b.index)
    ok=(a.iloc[:,:8]==b.loc[a.index].iloc[:,:8]).all(axis=1)
    assert ok.loc[TARGETS].all() and (a.tx!=b.loc[a.index].tx).sum()==1464
    print("Dropping differing row metadata",sum(~ok))
    a=a[ok]
    x=a.join(b.iloc[:,8:])
    assert x.columns[8:].to_list()==key
    return x,urls


def annotation(d,x):
    # Keep one interval mapping per accession for each genome.
    tmp=[]
    for k in REF:
        v=pd.read_table(d/k,header=None)
        v=v[~v[1].duplicated(False)]
        v=v.set_index(1).reindex(x.tx)
        v.index=x.index
        tmp.append(v)
    a,b=tmp
    equal=lambda v:((v[2]==x.chrom)&(v[4]+1==x.start)&(v[5]==x.end)&(v[3]==x.strand))
    keep=a[2].notna()&b[2].notna()
    print('Both unique',keep.sum(),'match mm9/mm10',*[sum(keep&equal(i)) for i in tmp])
    # Distinct locations in both builds. Exclude the prespecified targets
    # entirely for the global alignment check. Restrict to conventional chromosomes.
    ok=keep&(a[2]==b[2])&a[2].str.match('^chr([0-9]+|X|Y)$')&((a[4]>=b[5]+1000)|(b[4]>=a[5]+1000))
    independent=x.index[ok&~x.index.isin(TARGETS)]
    valid=x.index[keep]
    ref={}
    for label,v in zip(['mm9','mm10'],tmp):
        v=v.loc[valid]
        def expanded(k):return v[k].str.rstrip(',').str.split(',').explode().to_numpy(dtype=int)
        starts,ends=expanded(9),expanded(10)
        ix=np.repeat(np.arange(len(v)),v[8].to_numpy(int))
        assert len(starts)==len(ends)==len(ix) and (starts<ends).all()
        e=pd.DataFrame(dict(chrom=v[2].to_numpy()[ix],start=starts,end=ends,k=ix))
        ref[label]=(dict(tuple(e.groupby('chrom'))),np.bincount(ix,weights=ends-starts))
    print('Separate locations',len(independent),'targets missing',set(TARGETS)-set(valid))
    return ref,valid,independent


def integrate(a,b,h,points):
    # Cumulative base-weighted signal up to each half-open boundary.
    cum=np.r_[0.,np.cumsum((b-a)*h)]
    j=np.searchsorted(a,points,side='left')-1
    return cum[j+1]-np.where(j<0,0,np.maximum(0,b[j]-points)*h[j])


def genome(blob,key,ref,valid):
    with gzip.GzipFile(fileobj=io.BytesIO(blob)) as file:
        header=file.readline().decode()
        assert key in header
        bed=pd.read_table(file,names=['chrom','a','b','h'],dtype={'chrom':'category','a':'int32','b':'int32','h':'float64'})
    out={k:np.zeros(len(valid)) for k in ref}
    for name,t in bed.groupby('chrom',observed=True):
        a,b,h=t.a.to_numpy(),t.b.to_numpy(),t.h.to_numpy()
        assert (b>a).all() and (b[:-1]<=a[1:]).all()
        for lab,(refchr,lens) in ref.items():
            if name not in refchr:continue
            e=refchr[name]
            values=integrate(a,b,h,e.end.to_numpy())-integrate(a,b,h,e.start.to_numpy())
            out[lab]+=np.bincount(e.k,weights=values,minlength=len(valid))
    return pd.DataFrame({lab:t/ref[lab][1] for lab,t in out.items()},index=valid)


def test():
    rng=np.random.default_rng(20261218)
    for k in range(30):
        p=rng.choice(np.arange(101),20,replace=False)
        a,b=np.sort(p).reshape((-1,2)).T
        h=rng.random(len(a));z=np.zeros(101)
        for i,j,v in zip(a,b,h):z[i:j]=v
        assert np.allclose(np.r_[0,z.cumsum()],integrate(a,b,h,np.arange(102)))


if __name__=='__main__':
    d=Path(sys.argv[1])
    test()
    init(d,'--fetch' in sys.argv)
    x,urls=data(d)
    ref,valid,use=annotation(d,x)
    out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
    start=int(sys.argv[sys.argv.index('--start')+1]) if '--start' in sys.argv else 0
    for j,(key,url) in enumerate(urls.items()):
        if j<start:continue
        dest=out/('tr'+str(j)+'.csv')
        p=d/('track'+str(j)+'.gz')
        if p.exists():blob=p.read_bytes()
        elif '--fetch' in sys.argv:blob=get(url)
        else:raise FileNotFoundError(p)
        sha=hashlib.sha256(blob).hexdigest()
        assert sha==HASH[j]
        q=genome(blob,key,ref,valid)
        print('check',j,sha,len(blob),*(spearmanr(q.loc[use,c],x.loc[use,key]).statistic for c in q),flush=True)
        q.to_csv(dest)
