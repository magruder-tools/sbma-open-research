"""G11a–b. Case eligibility and direction. Post hoc, crude comparison only."""
from data import raw,save,N,pd,np
from scipy.stats import hypergeom
from math import comb
def integer_check(k,n,x):
    z=comb(N,n)
    u=sum(comb(k,i)*comb(N-k,n-i) for i in range(5,x))
    t=z-sum(comb(k,i)*comb(N-k,n-i) for i in range(5))
    return (t-u)/z,(t-u)/t
def expected(K,n=106,threshold=5):
    k=np.array(K,dtype=np.int64)
    h=hypergeom.sf(threshold-1,N,k,n)
    b=hypergeom.sf(np.maximum(threshold-1,(k*n)//N),N,k,n)
    c=n*(k/N)*hypergeom.sf(threshold-2,N-1,k-1,n-1)
    return h,b,c
def main():
    g,K=raw()
    a=g[g.gene=='AR'].copy()
    assert a.cc.min()>=5 and len(a)==84
    assert a.n.eq(106).all() and a.method.eq('Wald').all()
    assert a.iloc[9].code=='N40' and a.iloc[51].code=='Z370'
    n=106
    # Recalculate BH from rounded P values and compare with rounded printed q.
    z=np.sort(a.p.to_numpy())
    bh=np.minimum.accumulate((z*len(a)/np.arange(1,len(a)+1))[::-1])[::-1]
    err=max(abs(bh-np.sort(a.fdr.to_numpy())))
    h,b,c=expected(K)
    hd,bd,cd=expected(a.K)
    t=hypergeom.sf(a.cc.to_numpy()-1,N,a.K.to_numpy(),n)
    sel=t/hd
    for k,x,p,q in zip(a.K,a.cc,t,sel):
        ref=integer_check(int(k),n,int(x))
        assert np.allclose([p,q],ref,atol=1e-9,rtol=1e-9)
    a['expected']=a.K*n/N
    a['upper']=t
    a['upper_selected']=sel
    a['Pr_entry']=hd
    a['crude_sign']=np.sign(a.cc*N-a.K*n)
    # Only selected aggregate examples, by study code. No case histories.
    subset='R42 Z864 K20 I951 Z115 N390 N40 R32 R13 N328 M819'.split()
    assert set(subset)<=set(a.code)
    save('contrasts',a[a.code.isin(subset)][['row','code','cc','expected','Pr_entry','upper','upper_selected','OR','p','fdr']])
    save('direction',[dict(eligible=len(a),s7_codes=len(K),X5=sum(a.cc==5),exact_ne_cc=sum(a.cc!=a.exact),
        crude_up=sum(a.crude_sign==1),adjusted_up=sum(a.OR>1),up_both=sum((a.crude_sign==1)&(a.OR>1)),
        min_reported_q=min(a.fdr),min_recomputed_q=bh.min(),max_bh_abs_difference=err,
        crude_upper_below_05=sum(t<.05),selected_upper_below_05=sum(sel<.05),min_selected_upper=min(sel),
        eligible_null=h.sum(),crude_up_null=b.sum(),null_up_ratio=b.sum()/h.sum(),
        case_codes_observed=a.cc.sum(),case_codes_null=c.sum(),expected_at_gate=hypergeom.pmf(5,N,K,n).sum(),
        forced_up_rows=sum(a.K*n<5*N),forced_up_adjusted=sum((a.K*n<5*N)&(a.OR>1)),
        sum_individual_conditional_sign_probabilities=sum(bd/hd),sum_individual_conditional_counts=sum(cd/hd))])
if __name__=='__main__':main()
