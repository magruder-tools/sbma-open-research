"""G11. Published, aggregated Supplementary Tables from Cooper-Knock et al. v1 only.
No individual data, no redistribution of the workbook. Supply a local copy as argv[1] if preferred.
"""
from pathlib import Path
import sys,io,hashlib
import requests,openpyxl
import pandas as pd
import numpy as np
URL='https://assets-eu.researchsquare.com/files/rs-11478873/v1/86e14272f521337ea2ca7ec3.xlsx'
digest='a20a7c03b118a5451b217982b3ec56e93f89b2d8ffa71f1798c70313e2292985'
out=Path(__file__).resolve().parents[1]/'results'
N=484561
def save(name,records):
    out.mkdir(exist_ok=True)
    pd.DataFrame(records).to_csv(out/(name+'.csv'),index=False,float_format='%.10g',lineterminator='\n')
def raw():
    if len(sys.argv)>1:b=Path(sys.argv[1]).read_bytes()
    else:
        r=requests.get(URL,timeout=120);r.raise_for_status();b=r.content
    assert hashlib.sha256(b).hexdigest()==digest
    f=openpyxl.load_workbook(io.BytesIO(b),data_only=True,read_only=True)
    def frame(name):
        sh=next(s for s in f if s.title.startswith(name+' '))
        it=sh.values
        cols=next(it)
        return pd.DataFrame(list(it),columns=cols)
    g=frame('S7')
    assert g.shape==(13191,17)
    assert list(g.columns[5:8])==['Pathogenic-range carriers (n)','Carrier cases (n, exact)',
                                   'Carrier cases (n, complete-case frame)']
    g.columns=['gene','code','description','N','K','n','exact','cc','OR','lo','hi','CI','method','p','fdr','flag','model']
    g['row']=g.index+2
    assert not g.duplicated(['gene','code']).any() and g.gene.nunique()==19
    assert g.N.eq(N).all() and g.groupby('gene').n.nunique().eq(1).all()
    assert g.groupby('code').K.nunique().eq(1).all()
    assert (g.exact>=g.cc).all() and g.exact.min()==5 and g.cc.min()==4
    assert (g.K>=g.cc).all() and (g.n>=g.cc).all()
    K=g[g.gene!='AR'].groupby('code').K.first()
    assert len(K)==g.code.nunique()==4225 and K.sum()==6635247
    s=frame('S8b')
    s['n']=s.iloc[:,3]+s.iloc[:,4]
    assert (s.n+s.iloc[:,2]==s.iloc[:,1]).all()
    assert (s.set_index('Gene').n.reindex(g.gene).to_numpy()==g.n.to_numpy()).all()
    for key in ['AR','ARX','FMR1']:
        r=s[s.Gene==key].iloc[0]
        assert r.iloc[3]==0 and 'single allele' in r.iloc[8]
    ar=s[s.Gene=='AR'].iloc[0]
    assert (ar.iloc[1],ar.iloc[4])==(484215,106)
    assert list(frame('S2').iloc[1,[0,3,4]])==['AR',40,107]
    assert list(frame('S3').iloc[14,:4])==['AR',40,60500,3670]
    carriers={r[0]:int(r[4]) for r in frame('S2').values if r[0] in set(g.gene) and not pd.isna(r[4])}
    g.attrs['full']=carriers
    f.close()
    return g,K
