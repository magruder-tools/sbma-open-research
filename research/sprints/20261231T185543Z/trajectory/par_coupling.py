"""Stratified correlation and overlap checks on the 42 studied mouse libraries."""
import numpy as np
import pandas as pd
import sys,itertools
from collections import Counter,defaultdict
from pathlib import Path
from scipy.stats import rankdata
from source import save
from axis import allsamples,categories,preprocessing,subset,A,B
from mouse_pairing import triples
from pair_specificity import FOCUS
from mid_stats import groups

ROOT=Path(__file__).resolve().parent/'results'
X='Erdr1';Y='Mid1'
ZERO='GSM8146081';T1='GSM8714723'
def arms(meta):
    return meta[['series','age','group']].astype(str).agg('_'.join,axis=1).str.replace(A,'A').str.replace(B,'B')

def subset_ids(meta):
    a,b=groups(meta)
    combine=frozenset(a+b)
    t=triples(meta)
    done=[k for j in FOCUS for k in t[j[1]]]
    ctx={
     'all':meta.index.tolist(),'drop_zero':meta.index.drop(ZERO).tolist(),'drop_T1':meta.index.drop(T1).tolist(),
     'drop_both':meta.index.drop([T1,ZERO]).tolist(),
     'P7':meta.index[meta.age=='P7'].tolist(),'W13':meta.index[meta.age=='W13'].tolist(),
     'A':meta.index[meta.series==A].tolist(),'B':meta.index[meta.series==B].tolist(),
     'potential_pairs_A_only':meta.index.drop(done).tolist(),
     'potential_pairs_B_only':meta.index.drop([k for j in FOCUS for k in t[j[0]]]).tolist(),
     'P7_other':meta.index[(meta.age=='P7')&~meta.index.isin(combine)].tolist(),
     'no_REST':meta.index[~meta.index.isin(combine)].tolist(),'REST':a+b,'Rest4':a,'Rest3':b}
    for n,z in t.items():ctx['without_'+n]=meta.index.drop(z).tolist()
    return ctx

def residuals(y,g):
    z=np.array(y,dtype='float64',copy=True)
    for k in np.unique(g):
        j=np.flatnonzero(g==k)
        z[:,j]-=z[:,j].mean(1,keepdims=True)
    return z

def rankarms(y,g):
    z=np.array(y,dtype='float64',copy=True)
    for k in np.unique(g):
        j=np.flatnonzero(g==k)
        z[:,j]=rankdata(z[:,j],axis=1)
    return z

def pearson_all(t,y):
    den=np.linalg.norm(t,axis=1)*np.linalg.norm(y)
    return np.divide(t @ y,den,out=np.full_like(den,np.nan),where=den>1.e-12)

def concordance(a,b):
    ix,iy=np.triu_indices(len(a),1)
    d=np.sign(a[ix]-a[iy])*np.sign(b[ix]-b[iy])
    return np.sum(d>0),np.sum(d<0)

def permute_order(x,y,s,paired):
    # Integer concordance scores allow exact convolution over strata.
    a=np.asarray(x);b=np.asarray(y)
    counts=Counter({0:1})
    wins=loss=0
    remap={k:k for k in s.unique()}
    if paired:
        for h,k in FOCUS:
            if h in remap and k in remap:remap[k]=h
    for key in dict.fromkeys(remap.values()):
        indexes=[np.flatnonzero(s.to_numpy()==k) for k,c in remap.items() if c==key]
        n=len(indexes[0])
        assert n in (2,3) and all(len(v)==n for v in indexes)
        by=Counter()
        for perm in itertools.permutations(range(n)):
            score=0
            for v in indexes:
                l,r=concordance(a[v][list(perm)],b[v])
                if perm==tuple(range(n)):wins+=int(l);loss+=int(r)
                score+=int(l-r)
            by[score]+=1
        next_counts=Counter()
        for i,u in counts.items():
            for j,v in by.items():next_counts[i+j]+=u*v
        counts=next_counts
    assert counts[wins-loss]>0
    ge=sum(v for k,v in counts.items() if k>=wins-loss)
    return dict(agree=wins,opposed=loss,score=wins-loss,order_ge=ge,
        permutations=sum(counts.values()),fraction_ge=ge/sum(counts.values()))

def scan_one(x,y,g):
    p=np.stack([x,y])
    x,y=residuals(p,g)
    u,v=residuals(rankarms(p,g),g)
    var=np.dot(x,x)
    return dict(overall=pearson_all(p[1:]-p[1:].mean(1,keepdims=True),p[0]-p[0].mean())[0],
                within=pearson_all(y[None,:],x)[0],within_rank=pearson_all(v[None,:],u)[0],
                cross=np.dot(x,y),slope=np.dot(x,y)/var if var>1.e-12 else np.nan,
                x_resid=sum(x*x),y_resid=sum(y*y))

def measure(meta,d,subset0,res):
    key=arms(meta)
    for name,ids in subset0.items():
        g=key[ids]
        x=d.loc[X,ids].to_numpy()
        y=d.loc[Y,ids].to_numpy()
        base=dict(scope=name,libraries=len(x),arms=g.nunique())
        for matched in [False,True]:
            r=permute_order(x,y,g,matched)
            res['par_orders'].append(dict(**base,pair_orders=matched,**r))
        for transform,z in [('linear',np.stack([x,y])),('log05',np.log2(np.stack([x,y])+.5)),
           ('log10',np.log2(np.stack([x,y])+10)),('sqrt',np.sqrt(np.stack([x,y])))]:
            res['par_scope'].append(dict(**base,transform=transform,**scan_one(*z,g.to_numpy())))
    for name,h in triples(meta).items():
        x=d.loc[X,h].to_numpy();y=d.loc[Y,h].to_numpy()
        a,b=concordance(x,y)
        res['par_arm'].append(dict(arm=name,agree=a,opposed=b,mean_Erdr1=x.mean(),mean_Mid1=y.mean(),
           linear=pearson_all((x-x.mean())[None,:],y-y.mean())[0],gsm_high_Erdr1=h[x.argmax()],gsm_high_Mid1=h[y.argmax()]))
    for k in meta.index:
        ids=meta.index.drop(k)
        g=key[ids]
        z=d.loc[[X,Y],ids].to_numpy()
        for transform,t in [('linear',z),('log05',np.log2(z+.5))]:
            res['par_influence'].append(dict(omit=k,arm=key[k],transform=transform,**scan_one(*t,g.to_numpy())))

def genome(d,meta,ctx,center,res):
    key=arms(meta)
    keep=d.median(1)>=1
    assert keep[X] and keep[Y]
    for scope in ['all','P7','A','B','P7_other','REST','no_REST','drop_zero','potential_pairs_A_only','potential_pairs_B_only']:
        cols=ctx[scope];g=key[cols].to_numpy()
        z=d.loc[keep,cols]
        for label,p in [('raw',z.to_numpy()),('log05',np.log2(z.to_numpy()+.5)),('centered',center.loc[keep,cols].to_numpy()),('rank',rankarms(z.to_numpy(),g))]:
            q=residuals(p,g)
            for name,ref in [(X,Y),(Y,X)]:
                i=z.index.get_loc(name);j=z.index.get_loc(ref)
                c=pearson_all(q,q[i])
                c[i]=np.nan
                scores=pd.Series(c,index=z.index).dropna().sort_values(ascending=False,kind='stable')
                if ref not in scores:continue
                base=dict(scope=scope,transform=label,target=name,other=ref,n=len(scores))
                res['par_rank'].append(dict(**base,r=scores[ref],rank=1+(scores>scores[ref]+1.e-10).sum(),
                   tied=idx_ties(scores,scores[ref]),top=scores.index[0],top_r=scores.iloc[0],
                   next=scores.index[1],next_r=scores.iloc[1]))
                if scope in ('all','P7','P7_other'):
                    for k,u in enumerate(scores.index[:10],1):
                        res['par_top'].append(dict(**base,rank=k,gene=u,r=scores[u]))
def idx_ties(scores,target):return (abs(scores-target)<=1.e-10).sum()

def covariates(d,meta,ctx,source,res):
    tpm={g:d.loc[g] for g in ['Ar','Rest','Uts2','Uts2b','Xist','Eif2s3y','Ddx3y','Kdm5d','Uty',
           'Kdm5c','Eif2s3x','Ddx3x','Kdm6a','G530011O06Rik','Gm15726','Gm15247','Mid1-ps1','Gm47283','Asmt',
           'Tmsb4x','Hprt','Prps1','Tlr7','Alb','Ahsg','Apoa1','Fam135b','Hoxa5','Prkg1'] if g in d.index}
    fields={f'gene_{k}':np.log2(v+.5) for k,v in tpm.items()}
    for k,v in subset(source,d).items():
        if len(v)>1:fields['panel_'+k]=np.log2(d.loc[v]+.5).mean(0)
    for which,c in [('cord_major','mitochondrial hemoglobin ribosomal immunoglobulin top10_percent ten_percent positive'),
                    ('cord_runs','paired_fragments')]:
        t=pd.read_csv(ROOT/(which+'.csv')).set_index('gsm')
        for k in c.split():
            if k in t.columns:fields['library_'+k]=t[k]
    for kind,c in [('quality','r1_q30 r2_q30'),('summary','gc min_distinct n_fraction xist_strong y_strong')]:
        t=pd.concat([pd.read_csv(ROOT/f'read_{g}_{kind}.csv') for g in ('extra','focus')]).set_index('gsm')
        for k in c.split():fields['archive_'+k]=t[k]
    table=pd.DataFrame(fields).loc[meta.index]
    assert not table.isna().any().any()
    for scope in ['all','P7','no_REST','P7_other','REST','A','B']:
        ids=ctx[scope]
        g=arms(meta.loc[ids]).to_numpy()
        for k in table:
            for gene in [X,Y]:
                t=np.log2(d.loc[gene,ids].to_numpy()+.5)
                r=scan_one(table.loc[ids,k].to_numpy(),t,g)
                res['par_related'].append(dict(scope=scope,anchor=gene,measure=k,**r))
    for h in meta.index:
        base=dict(gsm=h,arm=arms(meta)[h],Mid1=d.loc[Y,h],Erdr1=d.loc[X,h])
        t=pd.read_csv(ROOT/'strand_by_sample.csv')
        for orientation in ('sense','opposite'):
            row=t[(t.gsm==h)&(t.policy=='gene')&(t.orientation==orientation)]
            for k in ['any_pair','strong','both','x_cds','par_cds','tail','junction','strong_x_cds','strong_tail']:
                base[orientation+'_'+k]=int(row[k].sum())
        res['par_link'].append(base)

def adjustment(d,meta,ctx,z,res):
    # The x,y slopes within treatment arms deliberately ignore between-arm differences.
    g=arms(meta)
    inputs=[('linear',d.loc[[X,Y]]),('sqrt',np.sqrt(d.loc[[X,Y]])),
        ('centered05',z.loc[[X,Y]])]
    for off in [.1,.5,1,5,10,25]:inputs.append(('log_'+str(off),np.log2(d.loc[[X,Y]]+off)))
    for label,values in inputs:
        for contrast,h in zip(['Rest4','Rest3'],groups(meta)):
            train=['all','drop_zero','REST','no_REST','P7_other',contrast]
            for name,idx in [('all',h),('retain_nonzero',[i for i in h if i!=ZERO])]:
                if h==idx and name!='all':continue
                for scope in train:
                    ids=ctx[scope]
                    if name=='retain_nonzero':ids=[j for j in ids if j!=ZERO]
                    m=scan_one(*values[ids].to_numpy(),g[ids].to_numpy())
                    coef=m['slope']
                    x,y=values[idx].to_numpy()
                    mask=np.isin(idx,h[:3])
                    diff=lambda a:np.mean(a[mask])-np.mean(a[~mask])
                    raw,delta=diff(y),diff(x)
                    pred=raw-delta*coef
                    assert abs(diff(y-coef*x)-pred)<1.e-8
                    log=label.startswith(('log_','centered'))
                    res['par_adjustment'].append(dict(comparison=contrast,transform=label,retain=name,
                      estimate_from=scope,n_train=len(ids),n_case=mask.sum(),n_control=(~mask).sum(),
                      train_r=m['within'],slope=coef,dx=delta,dy=raw,adjusted=pred,
                      original_ratio=2**raw if log else np.nan,adjusted_ratio=2**pred if log else np.nan))
            if label!='log_0.5':continue
            u,v=h[:3],h[3:]
            lo=max(d.loc[X,u].min(),d.loc[X,v].min());hi=min(d.loc[X,u].max(),d.loc[X,v].max())
            for l,j in itertools.product(u,v):
                delta=values.loc[X,l]-values.loc[X,j];ratio=d.loc[Y,l]/d.loc[Y,j]
                res['par_support'].append(dict(comparison=contrast,case=l,control=j,case_x=d.loc[X,l],control_x=d.loc[X,j],
                    case_y=d.loc[Y,l],control_y=d.loc[Y,j],dx=delta,Mid1_ratio=ratio,overlap_low=lo,overlap_high=hi,
                    both_supported=lo<=d.loc[X,l]<=hi and lo<=d.loc[X,j]<=hi,
                    within_1_25=abs(delta)<=np.log2(1.25),within_1_5=abs(delta)<=np.log2(1.5)))

def run(folder,other,source,out):
    meta,ann,d=allsamples(folder,other)
    assert (d.loc[X]==0).sum()>=1 and d.loc[X,ZERO]==0
    ctx=subset_ids(meta)
    _,_,z=next(preprocessing(d,meta,categories(folder,d.index)))
    res=defaultdict(list)
    measure(meta,d,ctx,res)
    adjustment(d,meta,ctx,z,res)
    covariates(d,meta,ctx,source,res)
    genome(d,meta,ctx,z,res)
    for name,t in res.items():save(out,name,t)
if __name__=='__main__':run(*sys.argv[1:])
