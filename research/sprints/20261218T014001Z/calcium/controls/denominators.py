"""P63b,i. Do sarcolipin and phospholamban RNA tell the same story?
Keep independent arms, matched sides and aliquots separate.
"""
from tracks import *
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from muscles import GEO as MOUSE, PIN,PIN2,PH,check,collect


def stats(x,mask,pair):
    u=x[mask];v=x[~mask]
    a=u.mean();b=v.mean()
    if pair:
        w=u-v
        omit=(sum(w)-w)/(len(w)-1)
    else:
        w=(u[:,None]-v).ravel()
        omit=np.r_[(sum(u)-u)/(len(u)-1)-b,a-(sum(v)-v)/(len(v)-1)]
    return [b,a,a-b,min(w),max(w),sum(w>0),len(w),min(omit),max(omit)]


def records(key,method,y,mask,pair,offsets):
    mask=np.asarray(mask,dtype=bool)
    assert y.index.is_unique and len(mask)==y.shape[1]
    pick=y.index.intersection(TARGETS)
    if not set(['Pln','Sln'])<=set(pick):return
    for pc in offsets:
        if pc=='native':
            z=y
        else:
            with np.errstate(divide='ignore',invalid='ignore'):z=np.log2(y+pc)
        ok=np.isfinite(z).all(axis=1)
        w=z.loc[ok]
        # Within each study center on the median cross-gene log deviation
        # from its row mean. This is a sensitivity, not an invariant standard.
        bg=w.sub(w.mean(axis=1),axis=0).median(axis=0)
        for sym in pick:
            if sym not in w.index:continue
            ref=['unchanged']
            if sym in ['Sln','Pln']:
                ref+=['Gapdh','Hprt','Ppia','Ttn','Acta1','Ckm','Atp2a1','Atp2a2','med']
                if sym=='Sln':ref+=['Pln']
            for f in ref:
                if f=='unchanged':adj=0
                elif f=='med':adj=bg
                elif f in w.index:adj=w.loc[f]
                else:continue
                q=(w.loc[sym]-adj).to_numpy()
                yield [key,method,pair,mask.sum(),(~mask).sum(),pc,sym,f,len(w),*stats(q,mask,pair)]


def old(d,c):
    pins={**MOUSE,**PIN,**PIN2,**{k:v for k,v in PH.items() if k.startswith(('Mus_', 'GSE121590'))}}
    check(d,pins)
    for name,y,mask,pair,method in collect(d,c,'all'):
        if not name.startswith(('day','dn','surgery14','array','whisker','TA48','soleus','bac','ar52','AR100Q','ar26')):continue
        if method=='frags':continue
        yield from records(name,method,y,mask,pair,['native'])
        if method!='intensity' and not name.startswith('bac'):
            a=2**y-.5
            a[a<1.e-9]=0
            yield from records(name,method,a,mask,pair,[0.,.05,1.])


def study(d,out,tracks):
    init(d,False,False)
    x,urls=data(d)
    for i,arm in enumerate(['C57','Balbc']):
        values=x.iloc[:,8+6*i:14+6*i]
        mask=np.arange(6)>=3
        yield from records(arm,'deposited',values,mask,False,[0.,.05,.5,1.])
        if tracks:
            v=[pd.read_csv(out/('tr'+str(j)+'.csv'),index_col=0)['mm9'] for j in range(6*i,6*i+6)]
            z=pd.concat(v,axis=1)
            assert z.notna().all().all()
            z[z<1.e-9]=0
            # Report associations and direction agreement. Integrated track
            # intensity per exonic base and FPKM have different scales.
            a=values.loc[z.index]
            for how,yy in [('deposited',a),('track',z)]:
                h=np.log2(yy+.01)
                delta=h.loc[:,mask].mean(axis=1)-h.loc[:,~mask].mean(axis=1)
                if how=='deposited':
                    first=delta
                else:
                    keep=(a.min(axis=1)>1)&~a.index.isin(TARGETS)
                    print(arm,'positive in all >1, non-target n',sum(keep),'rho',
                          spearmanr(delta[keep],first[keep]).statistic)
            yield from records(arm,'track',z,mask,False,[0.,.01])


if __name__=='__main__':
    d,c,out=map(Path,sys.argv[1:4])
    out.mkdir(exist_ok=True,parents=True)
    fields='study method pair cases reference offset gene denominator rows baseline exposed delta lo hi positive total omitMin omitMax'
    if '--old' in sys.argv:
        tab=pd.DataFrame(old(d,c),columns=fields.split())
        tab.to_csv(out/'past.csv',index=False,float_format='%.10g')
    else:
        tab=pd.DataFrame(study(d,out,'--tracks' in sys.argv),columns=fields.split())
        tab.to_csv(out/'day14.csv',index=False,float_format='%.10g')
    assert len(tab)>100
    print(tab.shape)
