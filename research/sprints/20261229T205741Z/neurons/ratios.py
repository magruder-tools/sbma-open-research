"""Test the post hoc within-line relative patterns against alternative markers."""
from human import *
def run(out):
    x=pd.read_csv(out/'human_values.csv')
    tags=PEP[:3]+['MOTOR']
    raw=[x.pivot(index='line',columns='gene',values=k).loc[GROUPS] for k in ['NT','P4']]
    rows=[];per=[];tally=[];support=[]
    for p in [0,1,5]:
        z=np.log2(np.stack([t[PEP[:3]+MN+PAN].to_numpy() for t in raw])+p)
        assert np.isfinite(z).all()
        for operator,f in [('mean',np.mean),('median',np.median)]:
            for panel,base in [('pan',PAN),('motor',MN)]:
                for nm,ref in [('full',base)]+[('drop_'+g,[k for k in base if k!=g]) for g in base]+[('only_'+g,[g]) for g in base]:
                    num={k:z[:,:,i] for i,k in enumerate(PEP[:3])}
                    if panel=='pan':
                        num.update(MOTOR=f(z[:,:,3:9],axis=2))
                    cols=PEP[:3]+MN+PAN
                    den=f(z[:,:,[cols.index(g) for g in ref]],axis=2)
                    for k,t in num.items():
                        scores=t-den
                        v=scores[1]-scores[0]
                        _,d,_=next(branches(scores))
                        u=d[1]-d[0]
                        rows.append(dict(marker=k,p=p,operator=operator,panel=panel,choice=nm,
                                        pos=(v>0).sum(),positive_donors=(u>0).sum(),median=np.median(v),min=v.min(),max=v.max(),
                                        donor_mean=u.mean(),cases=u[:4].mean(),controls=u[4:].mean()))
                        if nm=='full' and p==1:
                            per.append(dict(marker=k,operator=operator,panel=panel,**dict(zip(GROUPS,v))))
            if operator=='mean':
                for a,b in product_local(PEP[:3]+MN,PAN+MN):
                    if a==b or (a in MN and b in MN):continue
                    v=(z[1]-z[0])[:,cols.index(a)]-(z[1]-z[0])[:,cols.index(b)]
                    tally.append(dict(p=p,top=a,bottom=b,positive=sum(v>0),median=np.median(v),min=v.min(),max=v.max()))
        for j,(a,b) in enumerate(zip(z[0],z[1])):
            r=b-a
            for label,k in [('MN_pan',r[3:9,None]-r[None,9:]),('UTS2_pan',r[0]-r[9:]),('UTS2_MN',r[0]-r[3:9])]:
                support.append(dict(line=GROUPS[j],p=p,label=label,positive=np.sum(k>0),
                                   n=k.size,min=k.min(),median=np.median(k),max=k.max()))
    write(out,'ratio_choices',rows);write(out,'ratio_by_line',per);write(out,'ratio_individual',tally)
    write(out,'ratio_support',support)
def product_local(a,b):
    return [(i,k) for i in a for k in b]
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable checks')
    run(Path(sys.argv[1]) if len(sys.argv)>1 else HERE/'results')
