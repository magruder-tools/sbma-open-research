"""G11e. Sensitivity model using disjoint sets of summary rows. No individual data."""
from data import raw,save,N,np,pd
from scipy.stats import binom
from scipy.optimize import brentq
size=106
def link(p,m,mode):
    if mode=='opportunities':return -np.expm1(m*np.log1p(-p))
    if mode=='odds':return m*p/(1+(m-1)*p)
    if mode=='scale':return np.minimum(m*p,1)
    raise ValueError()
def summary(p,m,mode):
    q=link(p,m,mode)
    H=binom.sf(4,size,q)
    Y=size*q*binom.sf(3,size-1,q)
    return H.sum(),Y.sum()
def run(K,a):
    for cutoff in [5,7,10]:
        upper=K*size>=cutoff*N
        zones=['all','RZ','outside_RZ']
        # High-frequency codes always supply the calibration, regardless of target category.
        u=K[upper]/N
        A=a[a.K*size>=cutoff*N]
        low=A.cc.sum();high=low+4*(len(u)-len(A))
        for mode in ['opportunities','odds','scale']:
            mn,mx=[brentq(lambda m:size*link(u,m,mode).sum()-target,.05,3.) for target in [low,high]]
            for z in zones:
                inc=K.index.str[0].isin(list('RZ'))
                if z=='all':inc=np.ones(len(K),dtype=bool)
                elif z=='outside_RZ':inc=~inc
                v=K[(~upper)&inc]/N
                B=a[a.code.isin(v.index)]
                h,y=len(B),B.cc.sum()
                ref=summary(v,1.,mode)
                pred0=summary(v,mn,mode)
                pred1=summary(v,mx,mode)
                alt=[brentq(lambda m:summary(v,m,mode)[i]-target,.05,4.) for i,target in enumerate([h,y])]
                assert pred0[0]<=pred1[0] and pred0[1]<=pred1[1]
                yield dict(min_expected=cutoff,link=mode,held_group=z,
                    training_codes=len(u),train_null=u.sum()*size,pairs_min=low,pairs_max=high,
                    multiplier_min=mn,multiplier_max=mx,observed_eligible=h,H_ref=ref[0],H_min=pred0[0],H_max=pred1[0],
                    observed_pairs=y,Y_ref=ref[1],Y_min=pred0[1],Y_max=pred1[1],residual_min=y-pred1[1],residual_max=y-pred0[1],
                    fraction_min=(pred0[1]-ref[1])/(y-ref[1]),fraction_max=(pred1[1]-ref[1])/(y-ref[1]),
                    multiplier_matching_H=alt[0],multiplier_matching_Y=alt[1])
def main():
    g,K=raw()
    save('opportunity',list(run(K,g[g.gene=='AR'])))
if __name__=='__main__':main()
