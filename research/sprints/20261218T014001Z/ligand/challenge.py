"""P60b. Check what a 24-hour ligand response actually looks like.
Inputs are public mouse muscle counts. Read gene names from the frozen
within-project crosswalk. Medians are estimated over all eligible genes.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import sys,gzip,hashlib,tarfile,re,urllib.request
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'muscle'))
from acquire import get
from train import mapping,cpm,as_symbol
INPUT={
 'GSE245799_RAW.tar':('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE245nnn/GSE245799/suppl/GSE245799_RAW.tar',
                      '2b54c3728cdfe2e1dcf0912f668d3103fda7cbecdeda2ddcd6cb7d7d6e5a0b75'),
 'GSE245799.txt':('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE245799&targ=gsm&form=text&view=quick',
                   '10129f3ff07409670315d8d9eb3fc7ef58443bd9a43bed8967a92c46a3d23f27')}
SENTINELS='''Eda2r Map3k14 Nfkb2 Relb Eda Edar Traf2 Traf3 Traf6 Birc2 Birc3
Nfkbia Tnfaip3 Rel Rela Nfkb1 Chuk Ikbkb Tnfrsf12a Tnfsf12 Tnfrsf1a Osmr Osm
Fbxo32 Trim63 Myog Myod1 Mymk Mymx Chrng Myh4 Runx1 Ankrd1 Uchl1 Sln Gadd45a
Ppia Polr2a Tbp Hprt Ttn Acta1 Nmrk2 Aldh3a1 Ar Ubr4'''.split()
HELD='Cacna2d4 Gdap1 Ky Map2k6 Pax2 Shroom3 Sh2d4a Gm28653 5730419F03Rik'.split()


def check(path,sources=INPUT,fetch=False):
    path.mkdir(parents=True,exist_ok=True)
    for name,(url,sha) in sources.items():
        dest=path/name
        if fetch and not dest.exists():
            with urllib.request.urlopen(url,timeout=150) as h:data=h.read()
            assert hashlib.sha256(data).hexdigest()==sha
            dest.write_bytes(data)
        with dest.open('rb') as h:assert hashlib.file_digest(h,'sha256').hexdigest()==sha,name


def counts(path):
    text=(path/'GSE245799.txt').read_text()
    keys=re.findall(r'\^SAMPLE = (GSM\d+)\n(.*?)(?=\^SAMPLE|\Z)',text,flags=re.S|re.M)
    assert len(keys)==4
    data=[]
    with tarfile.open(path/'GSE245799_RAW.tar') as t:
        assert len(t.getnames())==4
        for j,(gsm,meta) in enumerate(keys):
            name='EDA-A2' if j>=2 else 'Control'
            short='EDA' if j>=2 else 'CON'
            arm=short+'_'+str(1+j%2)
            assert 'treatment: '+name+'\n' in meta
            assert '!Sample_title = Primary myotubes, '+name+', 24hrs, rep'+str(1+j%2)+'\n' in meta
            assert 'Mus musculus' in meta and 'GRCm39' in meta
            key=gsm+'_'+arm+'_HTSeq.txt.gz'
            assert '/'+key+'\n' in meta
            with gzip.GzipFile(fileobj=t.extractfile(key)) as f:
                y=pd.read_table(f,names=['id',arm],index_col=0)[arm]
            assert y.index.is_unique and (y>=0).all()
            data.append(y)
    z=pd.concat(data,axis=1)
    assert not z.isna().any().any()
    assert z.index.str.startswith('__').sum()==5
    z=z[~z.index.str.startswith('__')]
    assert z.index.str.match('^ENSMUSG[0-9]+$').all()
    return z


def log_factors(z):
    pos=z.loc[z.min(axis=1)>0]
    g=np.log(pos)
    v=(g.sub(g.mean(axis=1),axis=0)).median(axis=0)
    return np.exp(v)


def effect(y):
    upper=y.iloc[:,2:];ref=y.iloc[:,:2]
    assert y.shape[1]==4
    change=upper.mean(axis=1)-ref.mean(axis=1)
    return pd.DataFrame(dict(delta=change,minimum=upper.min(axis=1)-ref.max(axis=1),
                             maximum=upper.max(axis=1)-ref.min(axis=1)))


def response(path,cache):
    z=counts(path)
    a=mapping(cache)
    names=a.symbol.reindex(z.index)
    # Cross-check the stable IDs with the independent GSE305395 annotation.
    ref=pd.read_csv(get('ar52',cache),usecols=[0,2],index_col=0).iloc[:,0].reindex(z.index)
    s=names.notna()&~names.duplicated(False)
    agree=names.eq(ref)&~ref.duplicated(False)&s
    print('all, named uniquely, concordant symbols',len(z),s.sum(),agree.sum())
    print('assigned totals',z.sum().to_list())
    f=log_factors(z)
    print('median-ratio size factors',np.round(f.values,4))
    norm=z.div(f,axis=1)
    y=np.log2(cpm(z)+.5)
    e=effect(y)
    w=effect(np.log2(norm+1))
    r=e.assign(alt=w.delta,mean=cpm(z).mean(axis=1),
               base=norm.mean(axis=1),total=z.sum(axis=1),symbol=names,
               aligned=agree)
    report=r.loc[s].rename_axis('ensembl').reset_index().set_index('symbol')
    for j,v in enumerate(z.columns):report[v]=z.loc[report.ensembl,v].values
    print('unavailable sentinel names',sorted(set(SENTINELS)-set(report.index)))
    print('discordant names',report.index[(~report.aligned)&report.index.isin(SENTINELS)].to_list())
    return z,report


if __name__=='__main__':
    path,cache,out=map(Path,sys.argv[1:4])
    out.mkdir(parents=True,exist_ok=True)
    check(path,fetch='--fetch' in sys.argv)
    z,r=response(path,cache)
    s=r.loc[r.index.isin(SENTINELS+HELD)]
    print(s.reindex(SENTINELS).filter(items=['CON_1','CON_2','EDA_1','EDA_2','delta','minimum','maximum','alt']).round(3).to_string())
    s.to_csv(out/'sentinels.csv',float_format='%.9g')
