"""P60c. Probe partial and bidirectional transfer of a 24h RNA response."""
from adjacent import *
sys.path.insert(0,str(root/'aldehyde'/'ubr4'))
from transfers import datasets
from neighborhood import evaluate,score
from scipy.stats import spearmanr
from itertools import chain
COREG=['Eda2r','Nfkb2','Map3k14','Relb']
WATCH=SENTINELS+HELD+EXTRA


def rank(path,cache,out):
    z,r=response(path,cache)
    # Define tails using minimum separation across the four cross-arm differences.
    # Never train on the transfer dataset. Compare a second within-source scale.
    x=as_symbol(np.log2(z.div(log_factors(z),axis=1)+1),mapping(cache).symbol.reindex(z.index))
    u=effect(x)
    ranks={}
    for how,top in [('cpm',100),('cpm',30),('cpm',300),('median',100)]:
        q=r.loc[r.aligned&r['mean'].ge(5)&~r.index.isin(WATCH),
                  ['mean','delta','minimum','maximum']].copy()
        if how=='median':q[['delta','minimum','maximum']]=u
        q=q.rename(columns={'mean':'spatial','delta':'mean'})
        q['side']=0
        high=q.minimum.nlargest(top).index
        low=q.maximum.nsmallest(top).index
        assert not set(high)&set(low)
        q.loc[high,'side']=1;q.loc[low,'side']=-1
        key=how+str(top)
        ranks[key]=q
        print(key,len(q),q.minimum.loc[high].min(),q.maximum.loc[low].max(),flush=True)
        q.loc[q.side!=0].sort_values('mean').to_csv(out/(key+'_tails.csv'),float_format='%.9g')
    return ranks


def run(path,cache,out,stage='all'):
    out.mkdir(exist_ok=True,parents=True)
    ranks=rank(path,cache,out)
    scores=[];sentinels=[];direct=[]
    cols=['effect','permutation','allocations','drop_min','drop_max']
    it=additional(path,cache) if stage=='extra' else datasets(cache)
    if stage=='all':it=chain(additional(path,cache),it)
    for name,raw,t,paired,unknown,units in it:
        if name in ('injury_ad','injury_if'):continue  # GSE313229 covered above.
        y=normalize_alias(raw)
        t=np.asarray(t,dtype=bool)
        assert np.isfinite(y.values).all() and y.index.is_unique
        assert y.shape[1]==len(t) and 1<sum(t)<len(t)-1
        print(name,y.shape,flush=True)
        meta=dict(contrast=name,method=units,exposed=sum(t),reference=sum(~t),pair=paired,
                  unlinked=unknown)
        diff=y.loc[:,t].mean(axis=1)-y.loc[:,~t].mean(axis=1)
        markers=y.reindex(WATCH)
        targets=markers.loc[COREG]
        if not targets.isna().any().any():
            v=targets.mean(axis=0).values
            direct.append(dict(**meta,score='four',**dict(zip(cols,evaluate(v,t,paired,unknown)))))
        for gene,v in markers.iterrows():
            if v.isna().any():continue
            yy=v.to_numpy()
            sentinels.append(dict(**meta,gene=gene,mean_case=yy[t].mean(),mean_reference=yy[~t].mean(),
                                   **dict(zip(cols,evaluate(yy,t,paired,unknown)))))
        for key,r in ranks.items():
            available=r.loc[r.index.intersection(y.index)]
            high=y.loc[available.index[available.side==1]].mean(axis=0)
            low=y.loc[available.index[available.side==-1]].mean(axis=0)
            assert np.isfinite(high).all() and np.isfinite(low).all()
            q,h,l=score(y,r,8)
            for design,v in [('high_minus_low',(high-low).values),('high_matched',h),('low_matched',l),('spread_matched',h-l)]:
                a=available if design=='high_minus_low' else q
                c=dict(**meta,design=key,up=int((a.side==1).sum()),down=int((a.side==-1).sum()),
                       n=len(a),rho=spearmanr(a['mean'],diff.loc[a.index]).statistic)
                scores.append(dict(**c,score=design,**dict(zip(cols,evaluate(v,t,paired,unknown)))))
    for k,r in [('response',scores),('markers',sentinels),('four',direct)]:
        pd.DataFrame(r).to_csv(out/(stage+'_'+k+'.csv'),float_format='%.9g',index=False)


if __name__=='__main__':
    path,cache,out=map(Path,sys.argv[1:4])
    check(path,{**INPUT,**CYT,**sources()})
    run(path,cache,out,sys.argv[4] if len(sys.argv)>4 else 'all')
