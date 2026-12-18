"""L09. Multi-locus sign and score comparisons. No participant data."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from leads import names,HERE
from compare import setup
from openpyxl import load_workbook

GROUPS=['dual','cysOnly','bunOnly','neither','creatSpec','cystSpec']
FOCUS=['eda2r','art3','rgma']
REF=['Creatinine','Urea','cst3','Albumin']
COMPARE=FOCUS+['fabp3','ca3','ttn','mstn']


def inputs(kdir,folder,sbma,sun):
    folder=Path(folder)
    p=pd.read_csv(folder/'p.csv')
    b=pd.read_csv(folder/'b.csv')
    require=['rs','study','line','group','ea','oa','chrom','bp','direction']
    joint=p.merge(b[require+['sign','Creatinine','Urea','Albumin']],on=require,how='outer',
                  validate='1:1',indicator=True,suffixes=('','_b'))
    print('join',joint._merge.value_counts().to_dict())
    assert len(joint)==len(p)==len(b) and joint._merge.eq('both').all()
    targets=names(sbma)
    for k in REF+targets:
        orient='sign_b' if k in ['Creatinine','Urea','Albumin'] else 'sign'
        assert np.isfinite(joint[k]).all() and joint[k].ne(0).all()
        joint[k]*=joint[orient]
    main=joint.loc[~((joint.chrom==16)&joint.bp.between(18000000,23000000))].copy()
    uk=load_workbook(sun,read_only=True,data_only=True)
    ch={r[2].lower():int(r[6]) if str(r[6]).isdigit() else 23 for r in list(uk['ST3'].values)[3:] if str(r[2]).lower() in targets+['cst3']}
    ch.update(Creatinine=0,Urea=0,Albumin=4)
    assert set(ch)==set(targets+REF)
    ext={r[2]:r[25] for r in load_workbook(Path(kdir)/'41467_2021_24491_MOESM4_ESM.xlsx',read_only=True,data_only=True).worksheets[0].iter_rows(min_row=5,values_only=True)}
    main['ckdp']=main.rs.map(ext)
    blood=setup(sbma,sun)
    blood=blood[blood.ncr.notna()].copy()
    blood.index=blood.name.str.lower()
    blood=blood.loc[targets]
    print('encoding chromosome',[(k,ch[k])for k in COMPARE])
    print('n before/after regional exclusion',len(joint),len(main))
    print('sizes',main.groupby('group').size().to_dict())
    return main,targets,ch,blood,joint


def bychr(d,x,paired=False):
    # Small-sample t reference on the number of contributing chromosomes.
    labs=d.chrom.to_numpy()
    h=np.unique(labs)
    if paired:
        aa=d.group.eq('dual').to_numpy()
        bb=d.group.eq('neither').to_numpy()
        mu=x[aa].mean()-x[bb].mean()
        psi=aa*(x-x[aa].mean())/aa.sum()-bb*(x-x[bb].mean())/bb.sum()
        oth=[np.mean(x[aa&(labs!=v)])-np.mean(x[bb&(labs!=v)])for v in h]
    else:
        mu=x.mean()
        psi=(x-mu)/len(x)
        oth=[np.mean(x[labs!=v])for v in h]
    se=np.sqrt(len(h)/(len(h)-1)*sum(psi[labs==v].sum()**2 for v in h))
    w=se*stats.t.ppf(.975,len(h)-1)
    return dict(estimate=mu,lo=mu-w,hi=mu+w,se=se,p=2*stats.t.sf(abs(mu/se),len(h)-1) if se else np.nan,
                omit_min=min(oth),omit_max=max(oth),clusters=len(h))


def table(d,targets,ch):
    out=[]
    for g in GROUPS:
        q=d[d.group==g]
        assert len(q)
        for tag in REF+targets:
            x=q[tag].to_numpy()
            a=bychr(q,x)
            s=bychr(q,(x>0).astype(float))
            tail=stats.binomtest(sum(x>0),len(x),.5).pvalue
            reg=q[~((q.chrom==6)&q.bp.between(25e6,34e6))]
            val=dict(group=g,target=tag,n=len(q),npos=int(sum(x>0)),fraction=(x>0).mean(),
                sign_lo=s['lo'],sign_hi=s['hi'],p_binom=tail,median=np.median(x),
                no_pal=q[~q.pal][tag].mean(),no_chr=q[q.chrom!=ch[tag]][tag].mean(),no_mhc=reg[tag].mean(),
                trim5=stats.trim_mean(x,.05),no_largest=np.delete(x,np.argmax(abs(x))).mean(),
                rm5abs=np.delete(x,np.argsort(-abs(x))[:5]).mean(),
                strongest=q.iloc[np.argmax(abs(x))].rs,other_chr_positive=(q[q.chrom!=ch[tag]][tag]>0).mean(),
                ckd_gws_n=(q.ckdp<5e-8).sum(),ckd_gws=q[q.ckdp<5e-8][tag].mean(),
                **a)
            out.append(val)
    return pd.DataFrame(out)


def difference(d,targets):
    q=d[d.group.isin(['dual','neither'])]
    out=[]
    for tag in REF+targets:
        x=q[tag].to_numpy()
        a=bychr(q,x,True)
        s=bychr(q,(x>0).astype(float),True)
        out.append(dict(target=tag,sign=s['estimate'],sign_lo=s['lo'],sign_hi=s['hi'],**a))
    return pd.DataFrame(out)


def rho(x,y):
    return stats.spearmanr(x,y).statistic


def align(d,targets,blood):
    prof=[]
    for g in GROUPS:
        q=d[d.group==g]
        for kind in ['mean','fraction','median']:
            def get(sub):
                v=sub[targets]
                if kind=='fraction':return (v>0).mean()
                if kind=='median':return v.median()
                return v.mean()
            z=get(q)
            for dropped in [[],FOCUS]:
                tags=[t for t in targets if t not in dropped]
                def assess(y):
                    a,b,c=[rho(y[tags],blood.loc[tags,t])for t in ['ncr','ucr','ucp']]
                    return [a,b,c,b-a,c-a]
                ls=np.array([assess(get(q[q.chrom!=i]))for i in q.chrom.unique()])
                xx=assess(z)
                prof.append(dict(group=g,kind=kind,n=len(tags),ncr=xx[0],ucr=xx[1],ucp=xx[2],
                    u_n=xx[3],ucp_n=xx[4],min_u_n=ls[:,3].min(),max_u_n=ls[:,3].max(),
                    min_ucp_n=ls[:,4].min(),max_ucp_n=ls[:,4].max(),
                    nt=rho(z[tags],blood.loc[tags,'nt']),ut=rho(z[tags],blood.loc[tags,'ut'])))
    return pd.DataFrame(prof)


def showdf(z,cols):
    print(z[cols.split()].round(4).to_string(index=False))


def run(kdir,folder,sbma,sun,out):
    d,targets,ch,blood,joint=inputs(kdir,folder,sbma,sun)
    p=table(d,targets,ch)
    diff=difference(d,targets)
    print('focus and controls')
    g=p[p.target.isin(REF+COMPARE)]
    showdf(g[g.group.isin(['dual','neither'])],'group target n npos estimate lo hi median no_chr no_pal no_mhc rm5abs ckd_gws_n ckd_gws')
    print('differences')
    showdf(diff[diff.target.isin(REF+COMPARE)],'target sign sign_lo sign_hi estimate lo hi p omit_min omit_max')
    print('secondary sets')
    showdf(g[(~g.group.isin(['dual','neither']))&(g.target.isin(REF+FOCUS))],'group target n npos estimate lo hi')
    for tag in FOCUS+['cst3']:
        print('including UMOD',tag,joint[joint.group=='dual'][tag].mean())
    print('dual local positive counts, median')
    q=d[d.group=='dual'][FOCUS]
    print((q>0).sum(axis=1).value_counts().to_dict(),q.median().round(4).to_dict())
    print('rank comparisons',flush=True)
    r=align(d,targets,blood)
    showdf(r[r.kind=='mean'],'group n ncr ucr ucp u_n min_u_n max_u_n')
    for name,x in [('loci',p),('comparison',diff),('ranks',r)]:
        x.to_csv(Path(out)/(name+'.csv'),index=False,float_format='%.9g')


if __name__=='__main__':
    run(*sys.argv[1:])
