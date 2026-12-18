"""G11c,d. Retention expectations from public, thresholded summary tables."""
from data import raw,save,N,np
from gate import expected,hypergeom
from math import comb
def thin(m,k,n,g):
    # Number of successes in n drawn without replacement from m with k successes.
    h=hypergeom.sf(g-1,m,k,n)
    a=n*k/m*hypergeom.sf(g-2,m-1,k-1,n-1)
    return h,a
def recheck(m,k,n,g,h,a):
    # Independent rational check on a subset of the largest and smallest margins.
    for j in np.unique(np.linspace(0,len(k)-1,min(len(k),8)).astype(int)):
        z=int(k[j]);t=comb(m,n)
        left=[comb(z,r)*comb(m-z,n-r) for r in range(g)]
        b=(t-sum(left))/t
        c=n*z/m-sum(i*p for i,p in enumerate(left))/t
        assert abs(h[j]-b)<1e-9 and abs(a[j]-c)<1e-8
def group_adjust(raw,K):
    # Using exact/FULL counts requires S2. Input values audited against the workbook.
    pop=dict(AR=107,ARX=218,ATXN1=1418,ATXN2=44,ATXN8OS=3811,CACNA1A=77,CBL=15,CNBP=294,CSTB=245,
        DMPK=327,FMR1=1649,FXN=6703,GIPC1=97,HTT=1059,NIPA1=462,PABPN1=2529,PHOX2B=313,TBP=623,TCF4=39064)
    for fr in ['cc','exact']:
        assert set(pop)==set(raw.gene) and pop==raw.attrs['full']
        for gene,o in raw.groupby('gene'):
            m=int(o.n.iloc[0]) if fr=='cc' else pop[gene]
            for n in [106,96,77,50,43]:
                if n>m:continue
                for cutoff in [5,6,7,8,9,10,12,15,20] if n==106 and fr=='cc' else [5]:
                    y=o[o[fr]>=cutoff]
                    k=y[fr].to_numpy(dtype=np.int64)
                    h,a=thin(m,k,n,cutoff)
                    recheck(m,k,n,cutoff,h,a)
                    for category in ['all','RZ','outside_RZ']:
                        ok=y.code.str[0].isin(['R','Z']).to_numpy()
                        if category=='all':ok=np.ones(len(k),dtype=bool)
                        elif category=='outside_RZ':ok=~ok
                        yield dict(frame=fr,gene=gene,available=m,subsample=n,threshold=cutoff,
                            category=category,expected_codes=h[ok].sum(),expected_pairs=a[ok].sum())
def by_gate(K,a):
    for threshold in [5,6,7,8,9,10,12,15,20]:
        h,b,c=expected(K,106,threshold)
        p=a[a.cc>=threshold]
        for codegroup in (['all','RZ','outside_RZ','outside_RZKN']+sorted(set(K.index.str[0]))) if threshold==5 else ['all']:
            consider=lambda x:np.ones(len(x),dtype=bool)
            if codegroup.startswith('outside_'):consider=lambda x:~x.str[0].isin(list(codegroup.split('_')[1]))
            elif codegroup!='all':consider=lambda x:x.str[0].isin(list(codegroup))
            ok=consider(K.index)
            j=p[consider(p.code)]
            yield dict(category=codegroup,gate=threshold,n_codes=len(j),number_reference=h[ok].sum(),pairs=j.cc.sum(),
               pairs_reference=c[ok].sum(),excess=j.cc.sum()-c[ok].sum())
def by_prevalence(K,a):
    for k in range(5,16):
        common=K*106>=k*N
        y=a[a.K*106>=k*N]
        L=common.sum()
        missing=L-len(y)
        mu=K[common].sum()*106/N
        assert missing>=0
        yield dict(min_expected=k,codes=L,observed_rows=len(y),crude_up=(y.cc*N>y.K*106).sum(),
                adjusted_up_reported=(y.OR>1).sum(),pairs_low=y.cc.sum(),pairs_high=y.cc.sum()+4*missing,
                random=mu,minimum_ratio=y.cc.sum()/mu,maximum_ratio=(y.cc.sum()+4*missing)/mu)
def unobserved(K):
    # S1 full pairs minus margins in S7, under the common paired-codes definition.
    rem=int(6820168-K.sum())
    V=np.arange(1,rem+1)
    ratio=hypergeom.sf(4,N,V,106)/V
    where=int(np.argmax(ratio))
    k=int(V[where])
    assert 100<k<rem
    den=comb(N,106)
    chk=1-sum(comb(k,j)*comb(N-k,106-j) for j in range(5))/den
    assert abs(ratio[where]*k-chk)<1e-8
    yield dict(unseen_codes=12262-len(K),max_unseen_pairs=rem,max_prob_per_case=ratio[where],k_max=k,
        expected_codes_bound=rem*ratio[where],expected_pairs_bound=rem*106/N)
def dependence(K):
    # A simple upper bound on the tail of H using marginal distributions only.
    h=np.sort(expected(K)[0])[::-1];A=84
    early=np.cumsum(np.r_[0,h])[:A]
    best=(h.sum()-early)/(A-np.arange(A))
    # Poisson-binomial tail is a deliberately false independence benchmark.
    d=np.zeros(A+1);d[0]=1.
    for b in h:
        d[1:-1]=d[1:-1]*(1-b)+d[:-2]*b
        # No overflow mass needed since the final result uses the lower tail.
        d[0]*=1-b
    # The sum up to A-1 needs no accumulation above the cutoff.
    yield dict(assumed_target=A,mean=h.sum(),p_if_independent=1-sum(d[:-1]),
        bound_arbitrary_dependence=min(best),remove_top=int(np.argmin(best)))
def main():
    g,K=raw();a=g[g.gene=='AR']
    save('thinning',list(group_adjust(g,K)))
    save('by_gate',list(by_gate(K,a)))
    save('by_prevalence',list(by_prevalence(K,a)))
    save('omissions',list(unobserved(K)))
    save('dependence',list(dependence(K)))
if __name__=='__main__':main()
