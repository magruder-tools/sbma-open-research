"""Summarize observed pool-level differences and cross-check the published directions.
Shown log ratios are descriptive. Treating the nuclei as patients or mice would be incorrect.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from functools import lru_cache
import sys
from nuclei import WEEKS,CAND,annotation,source_sheets,save
from cells import GROUPS,EXTRA

@lru_cache(None)
def published(folder):
    book=source_sheets(folder)
    data={}
    for week in WEEKS:
        tab=book[f'Fig.6A A{week}vsW{week}']
        rows=[v for v in list(tab.values)[2:] if v[0] is not None]
        r=pd.DataFrame(rows,columns=['key','p','published','pct_A','pct_W','adjusted'])
        t=r[r.adjusted<.05].reset_index(drop=True)
        assert t.key.is_unique and t.published.is_monotonic_decreasing
        # Some names are stored as Excel date serials. Do not guess them.
        t['rank']=np.arange(1,len(t)+1)
        t['from_bottom']=len(t)+1-t['rank']
        data[week]=t
    book.close()
    assert set.intersection(*(set(data[w].key[:20]) for w in [3,6,9]))=={'Asic2','Fam155a','Meg3','Rbfox1'}
    top6=set(data[6].key[:20])
    assert not top6.intersection(' '.join([*GROUPS.values(),*EXTRA.values()]).split())
    return data

@lru_cache(2)
def pooled(cache,lib):
    with np.load(Path(cache)/(lib+'_bygate.npz'),allow_pickle=False) as f:
        return dict(f)

def effects(cache,week,gate,feat):
    data={}
    for arm in ['A','W']:
        x=pooled(cache,arm+str(week))
        k=list(x['labels']).index(gate)
        w=x['weight'][k]
        tot=x['count'][:,k]
        assert w>0
        for v,t in [('n',w),('raw',tot),('cpm',1e6*tot/tot.sum()),('unit',1e4*x['cell'][:,k]/w),('pct',x['detect'][:,k]/w)]:
            data[v+'_'+arm]=t
    r=pd.DataFrame(data,index=feat.index)
    r['mean_cpm']=(r.cpm_A+r.cpm_W)/2
    # Half-count floor applied on the pooled read scale. Offset adjusted proportionally to depth for equal rates.
    r['floor']=.5e6/min(r.raw_A.sum(),r.raw_W.sum())
    r['pool']=np.log2((r.cpm_A+r.floor)/(r.cpm_W+r.floor))
    r['cell']=np.log2((r.unit_A+.01*r.floor)/(r.unit_W+.01*r.floor))
    r['plus1']=np.log2((r.unit_A+1)/(r.unit_W+1))
    r['detect']=r.pct_A-r.pct_W
    return pd.concat([feat,r],axis=1)

def rho(x,y):
    if len(x)<4 or np.ptp(x.to_numpy())==0 or np.ptp(y.to_numpy())==0:return np.nan
    return spearmanr(x,y).statistic

def rank_checks(folder,cache,out):
    feat=annotation(folder)
    pub=published(folder)
    comparison=[];length=[];names=[];candidates=[];profiles=[]
    q6=pub[6].key[:20].tolist()
    assert len(q6)==20
    for w in WEEKS:
        expected=pub[w]
        expected=expected[expected.key.map(lambda a:isinstance(a,str))].copy()
        ref=effects(cache,w,'ol',feat)
        y=expected.merge(ref,on='key',validate='1:1',suffixes=('_paper',''))
        assert y.key.is_unique
        for col in ['cell','pool','plus1']:
            comparison.append(dict(week=w,metric=col,workbook_hits=len(pub[w]),matched=len(y),
                rho=rho(y[col],y.published),same_sign=(y[col]*y.published>0).mean(),
                median_abs_error=np.median(np.abs(y[col]-y.published)),
                mae_pct_A=np.mean(abs(y.pct_A-y.pct_A_paper)),mae_pct_W=np.mean(abs(y.pct_W-y.pct_W_paper))))
        for k,t in [('upper20',y[y['rank']<=20]),('lower20',y[y.from_bottom<=20]),
                    ('upper100',y[y['rank']<=100]),('lower100',y[y.from_bottom<=100]),('all',y)]:
            length.append(dict(week=w,set=k,n=len(t),median_span=t.span.median(),median_exon=t.exon.median(),
                greater500kb=(t.span>5e5).sum(),rho_span=rho(t.span,t.published),rho_exon=rho(t.exon,t.published),
                paper_median=t.published.median(),our_cell_median=t.cell.median()))
        for _,v in y[(y['rank']<=20)|(y.from_bottom<=20)|y.key.isin(q6)].iterrows():
            names.append(dict(week=w,gene=v.key,from_top=v['rank'],from_bottom=v.from_bottom,
                 span=v.span,exon=v.exon,paper=v.published,pool=v.pool,cell=v.cell,plus1=v.plus1))
        for gate in pooled(cache,'A'+str(w))['labels']:
            u=effects(cache,w,gate,feat)
            g=u[u.key.isin(CAND)]
            assert len(g)==len(CAND)
            for v in g.itertuples():
                candidates.append(dict(gate=gate,week=w,gene=v.key,weight_A=v.n_A,weight_W=v.n_W,counts_A=v.raw_A,counts_W=v.raw_W,
                    cpm_A=v.cpm_A,cpm_W=v.cpm_W,unit_A=v.unit_A,unit_W=v.unit_W,pct_A=v.pct_A,pct_W=v.pct_W,
                    pool=v.pool,cell=v.cell,plus1=v.plus1,detect=v.detect))
            # Exclude the selected twenty for background diagnostics.
            keep=u['unique']&(u.biotype=='protein_coding')&(u.raw_A+u.raw_W>=50)&~u.key.isin(q6)
            e=u[keep]
            for metric in ['pool','cell']:
                for label,s in [('background',e),('short',e[e.span<=50000]),('long',e[e.span>500000]),
                                ('six_week_top20',u[u.key.isin(q6)&(u.raw_A+u.raw_W>=50)])]:
                    profiles.append(dict(gate=gate,week=w,metric=metric,group=label,n=len(s),
                        positive=(s[metric]>0).sum(),median=s[metric].median(),mean=s[metric].mean(),
                        rho_span=rho(s.span,s[metric]),rho_exon=rho(s.exon,s[metric])))
    for name,rows in [('workbook',comparison),('length_tails',length),('selected',names),('candidates',candidates),('profiles',profiles)]:
        save(out,name,rows)

if __name__=='__main__':
    assert __debug__ and len(sys.argv)==4
    rank_checks(*sys.argv[1:])
