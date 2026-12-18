"""L09d/e. Secondary replication filter, strength matching, and profile stress tests."""
import sys,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats,optimize
import score
from score import FOCUS,COMPARE,REF,rho,bychr,showdf,load_workbook
from leads import Oxford


def ancillary(blood,sun,sbma):
    h=blood.copy()
    ref=list(load_workbook(sun,read_only=True,data_only=True)['ST25'].values)[3:]
    info={v[0].split(':')[2]:v[1:4]for v in ref if v[0]}
    h['base']=[info[x][0]for x in h.oid]
    h['counts']=[info[x][2]for x in h.oid]
    labs=list(load_workbook(sbma,read_only=True,data_only=True)['Fig4'].values)[2:]
    for site,col in [('NIH','ckN'),('UCL','ckU')]:
        ck={r[0]:float(r[3]) for r in labs if r[0] in set(h.name) and r[1]==site and r[2] in ('Creatinine.Kinase','Creatine.Kinase')}
        h[col]=[ck[k]for k in h.name]
    assert len(h)==40 and not h[['base','counts','ckN','ckU']].isna().any().any()
    return h


def assess(label,h,q,ctrl=()):
    if isinstance(q,pd.DataFrame):
        size=len(q)
        x=q[h.index].mean()
    else:
        x=q[h.index]
        size=0
    h=h.copy()
    h['value']=x
    keys=['value','ncr','ucr','ucp']
    vals=h[keys+list(ctrl)].rank().to_numpy()
    A=np.column_stack([np.ones(len(h)),vals[:,4:]])
    y=vals[:,:4]
    b=np.linalg.lstsq(A,y,rcond=None)[0]
    z=y-A @ b
    a,b,c=np.corrcoef(z.T)[0,1:]
    def raw(y):return rho(h.value,y)
    return dict(sample=label,control='+'.join(ctrl)or 'none',markers=size,n=len(h),
                ncr=a,ucr=b,ucp=c,gap=b-a,partial_gap=c-a,counts=raw(h.counts),
                base=raw(h.base),ckN=raw(h.ckN),ckU=raw(h.ckU))


def other(kdir,d):
    f=Path(kdir)/'41467_2021_24491_MOESM6_ESM.xlsx'
    assert hashlib.sha256(f.read_bytes()).hexdigest()=='346246948bef942463ff2cb4a90f289b3fbf8bb18387952e59d8c3aeac4643af'
    rows=list(load_workbook(f,data_only=True,read_only=True).worksheets[0].values)[5:]
    assert len(rows)==424
    sec={v[1]:(v[2],v[3],v[23],v[24],v[25],v[27])for v in rows}
    ext=[]
    for r in d.itertuples():
        if r.study!='SD2':
            ext.append((np.nan,False))
            continue
        ea,oa,b,s,p,ok=sec[r.rs]
        assert (r.ea,r.oa)==(ea,oa)
        ext.append((abs(b/s) if s else np.nan,ok==1 and b*r.effect>0))
    d['outside'],d['repl']=zip(*ext)
    d['score']=abs(d.effect_ckd/d.ckdse)
    print('external validation',sum(x[27]==1 for x in rows),d.groupby(['group','repl']).size().to_dict())
    return d


def check(cache,kdir,folder,sbma,sun,out):
    d,targets,ch,blood,whole=score.inputs(kdir,folder,sbma,sun)
    d=other(kdir,d)
    h=ancillary(blood,sun,sbma)
    xy=d[d.group.isin(['dual','neither'])].copy()
    a=xy[xy.group=='dual']
    b=xy[xy.group=='neither']
    analysis=[]
    scores=[]
    def result(name,aa,bb):
        both=pd.concat((aa,bb))
        for lab,t in [('D',aa),('N',bb)]:
            analysis.append(assess(name+'_'+lab,h,t))
        analysis.append(assess(name+'_difference',h,aa[targets].mean()-bb[targets].mean()))
        for tag in REF+COMPARE:
            tests=bychr(both,both[tag].to_numpy(),True)
            scores.append(dict(sample=name,target=tag,n_d=len(aa),n_n=len(bb),
                    D=aa[tag].mean(),N=bb[tag].mean(),**tests))
    result('all',a,b)
    sel=(d.ckdp<5e-8)&d.repl
    for lab,keep in [('replicated',d.repl),('strong',sel),('no_pal',~d.pal),
                     ('freq',((d.fcyst-d.freq).abs()<.1)&((d.fbun-d.freq).abs()<.1))]:
        result(lab,a.loc[keep[a.index]],b.loc[keep[b.index]])
    for metric in ['Creatinine','score','outside']:
        def match(aa,bb):
            x,y=aa[metric].to_numpy(),bb[metric].to_numpy()
            cost=np.abs(x[:,None]-y[None,:])
            assert np.isfinite(cost).all()
            i,j=optimize.linear_sum_assignment(cost**2)
            print('matched',metric,len(i),np.mean(x[i]),np.mean(y[j]),np.median(cost[i,j]),np.max(cost[i,j]))
            result('match_'+metric,aa.iloc[i],bb.iloc[j])
            close=cost[i,j]<=.5
            result('close_'+metric,aa.iloc[i[close]],bb.iloc[j[close]])
        match(a.dropna(subset=[metric]),b.dropna(subset=[metric]))
    src=Oxford('p',cache)
    Y=a[targets]
    for s in ['chisq_scale','se_scale']:
        yr=Y.copy()
        for key in targets:
            meta=src.m['traits/qd_ukb_'+key+'/.zattrs']
            scale=np.asarray([meta[s][str(v)] for v in a.chrom])
            yr[key]*=np.sqrt(scale) if s=='chisq_scale' else scale
        analysis.append(assess(s,h,yr))
    no_chr=pd.Series({k:a[a.chrom!=ch[k]][k].mean()for k in targets})
    analysis.append(assess('no_cis_chr',h,no_chr))
    cv=d.groupby('group')[targets].mean()
    for g in ['cystSpec','creatSpec','neither','cysOnly','bunOnly']:
        h[g]=cv.loc[g,h.index]
    base=a[targets].mean()
    selections=[('all40',h),('fullU',h[h.U==1]),('N50',h[h.N>.5]),
                ('fullN',h[h.N==1]),('N90_U90',h[(h.N>.9)&(h.U>.9)]),
                ('withoutThree',h.drop(FOCUS))]
    for label,hh in selections:
        if len(hh)<5:continue
        for ctrl in [[],['base'],['counts'],['base','counts'],['N','U','K'],
                ['ckN','ckU'],['nt','ut'],['cystSpec'],['creatSpec'],['neither'],['cysOnly'],['bunOnly'],
                ['base','counts','N','U','K','ckN','ckU','nt','ut']]:
            if len(hh)<=len(ctrl)+6:continue
            row=assess(label,hh,a,ctrl)
            analysis.append(row)
    t=pd.DataFrame(analysis)
    x=pd.DataFrame(scores)
    showdf(t[(t['control']=='none')|t['sample'].eq('all40')],'sample control markers n ncr ucr ucp gap partial_gap')
    showdf(x[x.target.isin(FOCUS)],'sample target n_d n_n D N estimate lo hi')
    print('leave one protein gap extremes',min((assess('omit',h.drop(i),a)['gap'],i)for i in h.index),
          max((assess('omit',h.drop(i),a)['gap'],i)for i in h.index))
    print('cross-profile correlations at 40 by 6')
    print(cv.T.corr(method='spearman').round(3))
    for label,f in [('sensitivity',t),('strength',x)]:
        f.to_csv(Path(out)/(label+'.csv'),float_format='%.8g',index=False)


if __name__=='__main__':
    check(sys.argv[6],*sys.argv[1:6])
