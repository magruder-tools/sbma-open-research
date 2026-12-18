"""H03f. Specificity of the change in SHBG. No treatment or disease inference."""
from replicate import *
from design import estimate

def periods(z,folder):
    d=cycle(z,folder,keep_index=True)
    labs=read_part(z,'TST',folder)
    d=d.join(labs[['LBXSHBG']],validate='1:1').reset_index(drop=True)
    D=cluster_design(d)
    for a in [1,2]:
        ok=d.RIAGENDR.eq(a)&d.age.between(55,79)&d.w.gt(0)&d.LBXSHBG.notna()
        for label,mask in [('all',ok),('fast8',ok&d.fast.ge(8)&d.PHDSESN.eq(0))]:
            for mode in ('geometric','arithmetic','clamp150'):
                v=d.LBXSHBG.copy()
                if mode=='geometric':v=np.log(v)
                if mode=='clamp150':v=v.clip(upper=150)
                calc,V=estimate(d,D,d.w,v,mask,'both',(65.,6.,28.,5.))
                m=calc['mean'];u=calc['se']
                if mode!='geometric':u/=m;m=np.log(m)
                skip=t.ppf(.975,calc['df'])*u
                yield dict(sex='M' if a==1 else 'F',period=z,restriction=label,measure=mode,
                    n=calc['n'],n_eff=calc['n_eff'],largest_weight=calc['max_weight'],df=calc['df'],
                    mean=np.exp(m),log_se=u,low=np.exp(m-skip),high=np.exp(m+skip))
def combine(f):
    for (a,label,mode),q in f.groupby(['sex','restriction','measure']):
        j=q.set_index('period').loc[['H','I','P','L']]
        x=np.log(j['mean'].to_numpy())
        v=j.log_se.to_numpy()**2
        # Equal weight per survey period, no pooling of raw sampling weights.
        for tag,w in [('later_earlier',np.array([-.5,-.5,.5,.5])),
                      ('P_I',np.array([0.,-1,1,0])),('L_H',np.array([-1.,0,0,1]))]:
            ratio=w @ x
            u=v*w*w
            s=np.sqrt(u.sum())
            df=u.sum()**2/np.sum(u*u/j.df.to_numpy())
            z=t.ppf(.975,df)*s
            yield dict(sex=a,restriction=label,measure=mode,comparison=tag,ratio=np.exp(ratio),
                    log_se=s,df=df,lo=np.exp(ratio-z),hi=np.exp(ratio+z))
if __name__=='__main__':
    path=sys.argv[1] if len(sys.argv)>1 else None
    a=pd.DataFrame([r for p in 'HIPL' for r in periods(p,path)])
    a.to_csv(root/'periods.csv',index=False,float_format='%.9g')
    b=pd.DataFrame(list(combine(a)))
    b.to_csv(root/'shifts.csv',index=False,float_format='%.9g')
    print(a[(a.restriction=='all')&(a.measure=='arithmetic')][['sex','period','mean','n','n_eff']].round(2))
    print(b[(b.comparison=='later_earlier')][['sex','restriction','measure','ratio','lo','hi']].round(3))
