"""P57c–d. Estimates and sensitivity analyses on published summaries.
Reads original images for measurement. No images or sample records exported.
"""
from pathlib import Path
import sys,hashlib,io,zipfile
import pandas as pd
import numpy as np
from PIL import Image
from scipy import special,stats,optimize

SOURCE=['87e840af3084883b1f894c386139b400231fc675cf7464ec00caca962d0ace94',
        '8e4a65f90b272625a13c14bee08ad7fb124ac41cb2c1b94efaca1634d2b2b899',
        '3ff99d416ee4c2e198a1e60d89f12a62a99a363a0cfaf0466ab7804577746912',
        '114cfc4dd781709deffbaf2770bee2ce1f35de044785b6fe71d1a6012a62a943']
PIXEL='22494a7cb4909a8fc612f8429d9ca2d951f451a2e4abb6226afbc352afd68ab9'
# Symptomatic and prediagnostic x centers, upper and lower row limits, zero tick,
# scale in pixels per NPX. Ends stay clear of text and axes.
BANDS={'ALDH3A1':(204,463,36,320,242.25,72.50/3),
       'GALNT5':(837,1075,32,314,230.75,80.35),
       'RBFOX3':(202,458,380,681,590.20,59.9),
       'CHCHD6':(842,1087,389,680,601.80,62.25),
       'CORO6':(548,818,784,1100,1018.35,53.50)}


def tables(f,d,r,out):
    a=pd.read_excel(f,sheet_name='Table S19')
    a.columns=['key','term','n','m','b','se','t','raw','bh']
    a.key=a.key.str.strip()
    assert a.term.nunique()==1 and len(a)==2920
    a['df']=special.stdtridf(a.raw/2,-abs(a.t))
    a['k']=(a.n+a.m-a.df).round().astype(int)
    assert np.allclose(a.t,a.b/a.se)
    assert np.max(abs(a.raw-2*stats.t.sf(abs(a.t),a.n+a.m-a.k)))<1e-8
    assert np.allclose(a.bh,stats.false_discovery_control(a.raw))
    assert list(a[a.bh<.05].key)==list(BANDS)
    print('Apparent parameter or missing-row counts',a.k.value_counts().sort_index().to_dict())
    print(a.iloc[:5][['key','n','m','b','se','raw','bh','df']].round(7))
    pd.DataFrame(a.k.value_counts().sort_index()).to_csv(out/'degrees.csv')
    u=a[~a.key.duplicated(False)].set_index('key')
    m=[]
    names=None
    for lab,file in [('discovery',d),('replication',r)]:
        x=pd.read_table(file)
        x=x[~x.Assay.duplicated(False)].set_index('Assay')
        v=u.join(x,how='inner',rsuffix='_Chia')
        assert len(v)==2850
        if lab=='discovery':names=list(v[(abs(v.logFC)>.5)&(v['adj.P.Val']<.05)].index)
        assert len(names)==33
        for k,g in [('all',v),('Chia33',v.loc[names]),('UKB5',v.loc[list(BANDS)]),
                    ('outside33',v[~v.index.isin(names)]),('control',v.loc[['NEFL']])]:
            m.append(dict(split=lab,group=k,n=len(g),opposite=sum(g.logFC*g.b<0),
                   rho=stats.spearmanr(g.b,g.logFC).statistic if len(g)>1 else np.nan))
    m=pd.DataFrame(m)
    print(m.round(4))
    m.to_csv(out/'directions.csv',index=False,float_format='%.9g')
    return a


def shape(im,key,j,cut,method):
    c=BANDS[key]
    x,top,bottom,zero,slope=c[j],*c[2:]
    y=np.arange(top,bottom)
    z=im[top:bottom,x-124:x+125].astype(float)
    # Only count color on either half, then recover the full width including
    # the white box plot. Do not count gray outlines as data by default.
    chroma=z[:,:,1]-z[:,:,0] if not j else z[:,:,0]-z[:,:,2]
    mask=chroma>=cut*(34 if not j else 122)
    p=np.arange(-124,125)
    right=np.where(mask,p+.5,0).max(axis=1)
    left=np.where(mask,.5-p,0).max(axis=1)
    weights={'both':right+left,'left':2*left,'right':2*right,
             'one_more':right+left+((left+right)>0),
             'outline':right+left+np.where(left+right>0,1.,.5)}[method]
    u=(zero-y)/slope
    a=weights/weights.sum()
    avg=u @ a
    sd=np.sqrt(((u-avg)**2) @ a)
    return avg,sd


def inflation(r,n,m):
    equal=((n-1)*r+m-1)/(n+m-2)*(1/n+1/m)
    unequal=r/n+1/m
    return np.sqrt(unequal/equal)


def inflation_test(a,ratios,out):
    # Illustrative exercise. Leave all other P values untouched. This cannot
    # supply corrected tests for the original covariate-adjusted analysis.
    result=[]
    for name,values in [('nominal',[1]*5),('r1.25',[1.25]*5),('r1.5',[1.5]*5),('r2',[2]*5),
                        ('r3',[3]*5),('r4',[4]*5),('density',ratios)]:
        p=a.raw.copy()
        entries=[]
        for (i,r),q in zip(a.iloc[:5].iterrows(),values):
            scale=inflation(q,r.n,r.m)
            t=abs(r.t)/scale
            dof=r.n+r.m-r.k
            p[i]=2*stats.t.sf(t,dof)
            crit=optimize.brentq(lambda x:inflation(x,r.n,r.m)-abs(r.t)/stats.t.ppf(1-.05/2920/2,dof),
                                  .0001,100)
            entries.append(dict(trial=name,key=r.key,varratio=q,se_multiple=scale,p=p[i],
                                critical_ratio_bonf=crit))
        adjusted=stats.false_discovery_control(p)
        for i,v in enumerate(entries):v.update(bh=adjusted[i],total_below05=sum(adjusted<.05))
        result.extend(entries)
    b=pd.DataFrame(result)
    print(b.pivot(index='trial',columns='key',values='bh').round(4))
    print(b[b.trial=='density'].round(5).to_string(index=False))
    b.to_csv(out/'sensitivity.csv',index=False,float_format='%.10g')


def figures(f,a,out):
    with zipfile.ZipFile(f)as archive:
        data=next(archive.read(j)for j in archive.namelist()
                  if j.endswith('.png') and hashlib.sha256(archive.read(j)).hexdigest()==PIXEL)
    im=np.asarray(Image.open(io.BytesIO(data)).convert('RGB'))
    assert im.shape==(1144,1241,3)
    results=[];ratios=[]
    for i,key in enumerate(BANDS):
        r=a.iloc[i]
        for cut in [.03,.15,.40,.7,.9]:
            for method in ['both','left','right','one_more','outline']:
                x,u=shape(im,key,0,cut,method)
                y,v=shape(im,key,1,cut,method)
                diff=y-x
                ratio=(u/v)**2
                eq=np.sqrt(((r.n-1)*u*u+(r.m-1)*v*v)/(r.m+r.n-2)*(1/r.m+1/r.n))
                welch=np.sqrt(u*u/r.n+v*v/r.m)
                primary=cut==.15 and method=='both'
                if primary:ratios.append(ratio)
                results.append(dict(key=key,method=method,cut=cut,primary=primary,
                     delta=diff,symptom_mean=x,before_mean=y,symptom_sd=u,before_sd=v,
                     varratio=ratio,eq_se=eq,welch_se=welch,reported_se=r.se,adjusted=r.b))
    v=pd.DataFrame(results)
    v.to_csv(out/'figures.csv',index=False,float_format='%.9g')
    print(v[v.primary].round(4).to_string(index=False))
    print(v.groupby('key')[['delta','varratio','eq_se']].agg(['min','max']).round(3))
    inflation_test(a,ratios,out)


if __name__=='__main__':
    file,fig,d,r,o=sys.argv[1:]
    for f,h in zip([file,fig,d,r],SOURCE):assert hashlib.sha256(Path(f).read_bytes()).hexdigest()==h
    a=tables(file,d,r,Path(o))
    figures(fig,a,Path(o))
