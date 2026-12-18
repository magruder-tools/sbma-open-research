"""Predict relative mouse RNA changes on chromosomes held out from coefficient fitting."""
from strata import *
from scipy.stats import rankdata

def frame(f,ann,C):
    g=f.copy()
    g['expression']=np.log2(g.mean_control+.5)
    g['length']=np.log2(ann.length.reindex(f.index)+1)
    g['chromosome']=ann.chr.astype(str)
    g=g[g.chromosome.isin(map(str,range(1,20)))].copy()
    for st in C:
        if st.key in ('ar52','ar26','mdx_mTR','dn21ta','day7','day1','day3','r62','sca1'):
            for hi,lo in pairs(st):g[st.key+'_'+hi]=g.symbol.map(signed_diff(st,hi,lo))
    return g

def validation(g,keys,yname,zname,method='fold',strata='all'):
    v=g[keys+[zname,yname,'chromosome','LSD1','GR']].dropna()
    side=v.chromosome.astype(int).values%2
    y=v[yname].to_numpy()
    x=v[keys+[zname]].to_numpy()
    if method=='rank':
        x=rankdata(x,axis=0)/len(y)
        y=rankdata(y)/len(y)
    elif method=='clipped':
        x[:,2:]=np.clip(x[:,2:],-3,3)
        y=np.clip(y,-3,3)
    design=np.c_[np.ones(len(y)),x]
    a=np.zeros_like(y); b=np.zeros_like(y)
    coef=[]
    for j in [0,1]:
        use=side==j
        xa=design[use,:-1]
        xb=design[use]
        null=np.linalg.lstsq(xa,y[use],rcond=None)[0]
        ext=np.linalg.lstsq(xb,y[use],rcond=None)[0]
        coef.append(ext[-1])
        a[~use]=design[~use,:-1] @ null
        b[~use]=design[~use] @ ext
        # Frisch–Waugh–Lovell verification on training data.
        rz=xb[:,-1]-xa @ np.linalg.lstsq(xa,xb[:,-1],rcond=None)[0]
        assert np.isclose(rz @ (y[use]-xa @ null)/(rz @ rz),ext[-1])
    L,G=(v.LSD1<=2000).values,(v.GR<=2000).values
    groups={'all':np.ones(len(y),bool),'LSD1':L,'GR':G,'both':L&G,'neither':~L&~G,'LSD1_only':L&~G,'GR_only':G&~L}
    out=[]
    for name,h in groups.items():
        sst=((y[h]-y[h].mean())**2).sum()
        base=((y[h]-a[h])**2).sum()
        full=((y[h]-b[h])**2).sum()
        out.append(dict(response=yname,extra=zname,method=method,test_set=name,n=h.sum(),
                       beta_even=coef[0],beta_odd=coef[1],R2_base=1-base/sst,R2_full=1-full/sst,
                       added_R2=(base-full)/sst,error_reduction=1-full/base))
    return out

def run(g,out):
    baseline=['expression','length']
    first=baseline+['stage']
    second=first+['injury_ad_injured','injury_if_injured','day14_DN']
    third=second+['ar45_disease']
    targets=['treatment','bmp_disease','injury_stage_PX','injury_stage_DX','injury_stage_MX',
       'day90_DN','surgery14_denervation','mdx_mTR_mdx_mTR','dn21ta_DEN','gc_Male_CORT',
       'gc_Female_CORT','ar52_AR113Q','ar52_ASO','ar26_AR113Q',
       'r62_case','sca1_case','cachexia_fasted','cachexia_KIC','cachexia_KIC_vs_fasted']
    r=[]
    for i,keys in enumerate([baseline,first,second,third,third+['bmp_disease']]):
        for name in (targets if i in [2,3] else ['treatment']):
            for extra in ['KO','stat']:
                for m in (['fold','clipped','rank'] if extra=='KO' else ['fold']):
                    r.extend(dict(model=i,**t) for t in validation(g,keys,name,extra,m))
    q=pd.DataFrame(r)
    q.to_csv(out/'projected.csv',index=False,float_format='%.10g')
    keep=q[(q.extra=='KO')&(q.method=='fold')&(q.test_set=='all')&((q.model==3)|(q.response=='treatment'))]
    print(keep[['response','model','n','beta_even','beta_odd','R2_base','R2_full','added_R2','error_reduction']].round(4).to_string(index=False))
