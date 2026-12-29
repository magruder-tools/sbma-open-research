"""Checked inputs and common functions for three mouse muscle datasets."""
from pathlib import Path
import gzip,csv,hashlib,io,tempfile,os,urllib.request
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
TARGETS=['Sln','Atp2a1','Atp2a2','Chrng','Eda2r','Ar','Pla2g4b','Gask1b','Gask1b-as1',
         'Chrne','Uts2','Mstn','Myog','Musk','Runx1','Gadd45a','Hdac4',
         'Acta1','Myh1','Myh2','Myh4','Myh7','Pln','Sln','Casq1','Casq2','Ppargc1a']
TARGETS=list(dict.fromkeys(TARGETS))
PLATFORMS={'GSE61886':'GPL6371','GSE68441':'GPL11202'}
DEN=['Atp2a1','Atp2a2','Chrng']
def source(folder, series, manifest=HERE/'sources.tsv'):
    files={}
    with manifest.open() as f:
        items=list(csv.DictReader(f,delimiter='\t'))
    for r in items:
        if r['series'] not in series:continue
        n=int(r['bytes'])
        p=folder/r['series']/r['file']
        if not p.exists():
            p.parent.mkdir(exist_ok=True,parents=True)
            with tempfile.NamedTemporaryFile(dir=p.parent,delete=False) as tf:
                with urllib.request.urlopen(r['url'],timeout=180) as s:
                    h=hashlib.sha256()
                    while (b:=s.read(2**20)):
                        tf.write(b)
                        h.update(b)
                        assert tf.tell()<=n
                assert tf.tell()==n and h.hexdigest()==r['sha256'],p.name
            os.replace(tf.name,p)
        with p.open('rb') as f:
            assert p.stat().st_size==n and hashlib.file_digest(f,'sha256').hexdigest()==r['sha256'],p.name
        files[r['file']]=p
    return files

def table(files,gse):
    cols={}
    with gzip.open(files[gse+'_series_matrix.txt.gz'],'rt') as f:
        for l in f:
            if l.startswith('!series_matrix_table_begin'):break
            if l.startswith('!Sample_'):
                key,*vals=next(csv.reader([l],delimiter='\t'))
                key=key[8:]
                if key.startswith('characteristics_ch'):
                    names=set(v.split(': ',1)[0] for v in vals)
                    if len(names)>1:continue
                    k,=names
                    key=key[-3:]+'_'+k
                    vals=[v.split(': ',1)[-1] for v in vals]
                cols.setdefault(key,vals)
        m=pd.DataFrame(cols).set_index('geo_accession')
        if gse=='GSE216372':return m,None
        x=pd.read_csv(f,sep='\t',index_col=0,comment='!',na_values=['null','NA'])
        assert x.index.is_unique and m.index.is_unique and list(m.index)==list(x.columns)
        return m,x

def platform(files,gpl):
    p,=[v for k,v in files.items() if k.startswith(gpl)]
    with (gzip.open if p.suffix=='.gz' else open)(p,'rt',errors='replace') as f:
        for line in f:
            if line.startswith('!platform_table_begin'):break
        lines=io.StringIO()
        for line in f:
            if line.startswith('!platform_table_end'):break
            lines.write(line)
        lines.seek(0)
        d=pd.read_csv(lines,sep='\t',quoting=csv.QUOTE_NONE,keep_default_na=False,dtype=str).set_index('ID')
        assert d.index.is_unique
        return d

def write(out,key,rows):
    out.mkdir(exist_ok=True,parents=True)
    pd.DataFrame(rows).to_csv(out/(key+'.csv'),index=False,float_format='%.10g',lineterminator='\n')

def ratio_fold(a,b):
    # Matrix columns are independent libraries, rows are numerator and denominator.
    u,v=a.mean(1),b.mean(1)
    if min(u.min(),v.min())<=0:return np.nan
    return (u[0]/u[1])/(v[0]/v[1])

def ordering(a,b):
    d=np.subtract.outer(a,b)
    return int((d>0).sum()),int((d==0).sum()),int(np.isfinite(d).sum())

def bounds(choices):
    v=[r for r in choices if np.isfinite(r)]
    return min(v,default=np.nan),max(v,default=np.nan),len(v)
