"""P57e. Technical, age and sex checks for published group contrasts."""
from pathlib import Path
import re,gzip,sys,hashlib
import numpy as np
import pandas as pd
from scipy import stats
from itertools import combinations
from counts import get,TARGET
from human import array,PROBE
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'muscle'))
import aging


def series(folder):
    old,extra=aging.LABELS,aging.EXTRA
    aging.LABELS=['ALDH3A1']
    aging.EXTRA=[]
    for k,cs in [(164471,('older','younger','M')),(144304,('Fit','Young','M')),
                 (167186,('Old Healthy','Young Healthy','U'))]:
        d,r,n,c,q=aging.counts(k,folder,{'ALDH3A1':TARGET})
        f=aging.compare(k,'ALDH3A1',d,r,n,c,*cs)
        yield f
    aging.LABELS=old
    aging.EXTRA=extra


def restricted(y,g,z):
    a=np.array([x for x in combinations(range(len(g)),int(sum(g)))if sum(g*z)==sum(z[list(x)])])
    s=y[a].sum(axis=1)
    d=s/sum(g)-(y.sum()-s)/sum(~g)
    ref=y[g].mean()-y[~g].mean()
    assert np.isclose(d,ref).any()
    x=np.column_stack([np.ones(len(g)),g,z])
    b=np.linalg.lstsq(x,y,rcond=None)[0]
    return dict(ALS=len(y[g]),control=len(y[~g]),males_ALS=int(sum(g*z)),males_control=int(sum((~g)*z)),
                contrasts=len(a),coef=b[1],p_abs=np.mean(abs(d)>=abs(ref)-1e-8),
                p_centered=np.mean(abs(d-d.mean())>=abs(ref-d.mean())-1e-8),
                p_double=min(1,2*min(np.mean(d<=ref+1e-8),np.mean(d>=ref-1e-8))),
                positive_tail=np.mean(d>=ref-1e-8))


def check(folder,out):
    x,md=get(folder)
    d=md.arm.eq('ALS').values
    sex=md.male.values
    y=(x.loc[TARGET]/x.sum()*1e6).values
    rows=[]
    for key,z in [('cpm',y),('log2',np.log2(y)),('logplus',np.log2(y+.5)),('rank',stats.rankdata(y))]:
        rows.append(dict(gse=215364,method=key,**restricted(z,d,sex)))
    for key in [41414,122261]:
        v,g,site,_=array(folder,key)
        ss=gzip.open(folder/f'GSE{key}.txt.gz','rt').read().split('^SAMPLE = ')[1:]
        sex=np.array([int(re.search(r'!Sample_characteristics_ch1 = (?:Sex|gender): (.*)',s)[1].strip().lower()=='male')for s in ss])
        assert len(sex)==len(g)
        for model,t in [('all',g==g),('deltoid',site=='deltoid')]:
            if not t.any():continue
            h=v.loc['ALDH3A1'].values[t]
            rows.append(dict(gse=key,method=model,**restricted(h,g[t]=='ALS',sex[t])))
    q=pd.DataFrame(rows)
    print(q.round(4).to_string(index=False))
    q.to_csv(out/'conditional.csv',index=False,float_format='%.9g')


if __name__=='__main__':
    folder,cache,out=map(Path,sys.argv[1:])
    check(folder,out)
    a=pd.DataFrame(series(cache))
    print(a[['gse','n1','n2','delta','cpm_delta','welch_p']].round(3).to_string(index=False))
    a.to_csv(out/'age.csv',index=False,float_format='%.9g')
