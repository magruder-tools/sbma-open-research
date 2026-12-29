"""Sensitivity of the 2026 shoulder versus hand comparison to scale and pairing.
Only marginal first-amplitude summaries and approximate response distributions enter.
"""
from common import *
from figures import dots,frequencies,envelope,AMPS,N
from scipy.optimize import linear_sum_assignment
from itertools import product

def weights(vec,matched,minimum):
    chosen=vec[:matched] if minimum else vec[len(vec)-matched:]
    return np.r_[chosen,np.zeros(len(vec)-matched)]/100

def bound(w,amp,mult,lower):
    # Apply Cauchy after centering weights. For the minimum retain the m smallest
    # weights, since unobserved amplitudes cannot be negative. A negative voltage
    # CHANGE (growth) is allowed. The stated amplitude itself is nonnegative.
    mu,sd=amp;n=len(w)
    s=w.sum();norm=np.linalg.norm(w-w.mean())
    loss=.05*abs(s)+math.sqrt(n)*(sd+.05)*mult*norm
    return mu*s+(-1 if lower else 1)*loss

def sign(z1,z2,m):
    # Rectangular matching via dummy rows/columns. Exactly m real edges.
    a,b=len(z1),len(z2)
    def solve(v):
        z=np.zeros((a+b-m,a+b-m))
        z[:a,:b]=v;z[a:,b:]=100000
        k,j=linear_sum_assignment(z)
        pick=(k<a)&(j<b)
        assert pick.sum()==m
        return int(z[k,j].sum())
    return solve(z1[:,None]>z2),-solve(-(z1[:,None]<=z2).astype(int))

def run(doc,out):
    freq=frequencies(doc)
    blocks=[dots(doc,k)[0] for k in [55,82,105]]
    marks={m:np.array([b[m] for b in blocks]) for m in N if m!='Face'}
    for m,t in marks.items():
        assert t.shape==(3,N[m]) and np.ptp(t,axis=0).max()<.15
    rows=[];base=[];paired=[]
    for req in [True,False]:
        for delta in [.75,1.,1.5,2.,3.]:
            specs={}
            for m in marks:
                z=marks[m]
                lo=envelope(z.min(axis=0),freq[m],delta,req)[0]
                hi=envelope(z.max(axis=0),freq[m],delta,req)[1]
                specs[m]=(lo,hi)
                for mult in [1.,1.5,2.]:
                    l=bound(lo/100,AMPS[m],mult,True)/len(lo)
                    h=bound(hi/100,AMPS[m],mult,False)/len(hi)
                    base.append(dict(muscle=m,cutoffs=req,shift_pp=delta,sd_multiple=mult,
                                     pct_mean_lower=lo.mean(),pct_mean_upper=hi.mean(),mv_lower=l,mv_upper=h))
            for a,b in product(('Del','Trap'),('ADM','APB')):
                n1,n2=N[a],N[b]
                low1,high1=specs[a];low2,high2=specs[b]
                for m in range(n1+n2-40,min(n1,n2)+1):
                    l1=weights(low1,m,True);u2=weights(high2,m,False)
                    u1=weights(high1,m,False);l2=weights(low2,m,True)
                    assert len(l1)==n1 and len(u2)==n2
                    pct_gap=(l1.sum()-u2.sum())*100/m
                    # Worst-case number of within-person differences greater than 0, separately for all m.
                    win_min,nonwin_max=sign(low1,high2,m)
                    assert m-win_min==nonwin_max
                    # For one-dimensional values the greedy matching count must agree.
                    can_avoid=0
                    for t in high2:
                        if can_avoid<n1 and low1[can_avoid]<=t:can_avoid+=1
                    assert win_min==max(0,m-can_avoid)
                    paired.append(dict(shoulder=a,hand=b,cutoffs=req,shift_pp=delta,paired=m,
                         mean_gap_pp_min=pct_gap,shoulder_larger_min=win_min,
                         larger_share_min=win_min/m,
                         sign_p_upper=signp(win_min,m-win_min) if 2*win_min>m else 1.))
                    for mult in (1.,1.5,2.):
                        l_mv=(bound(l1,AMPS[a],mult,True)-bound(u2,AMPS[b],mult,False))/m
                        h_mv=(bound(u1,AMPS[a],mult,False)-bound(l2,AMPS[b],mult,True))/m
                        rows.append(dict(shoulder=a,hand=b,cutoffs=req,shift_pp=delta,
                                    sd_multiple=mult,paired=m,lower_mv=l_mv,upper_mv=h_mv))
    save(out,'voltage_all',base);save(out,'voltage_paired',rows);save(out,'ordering',paired)
    compact=[]
    for use,delta,mult,a,b in product((True,False),(.75,1.,1.5,2.,3.),(1.,1.5,2.),('Del','Trap'),('ADM','APB')):
        vals,paired_vals={},[]
        for v in base:
            if (v['cutoffs'],v['shift_pp'],v['sd_multiple'])==(use,delta,mult):vals[v['muscle']]=v
        for v in rows:
            if (v['cutoffs'],v['shift_pp'],v['sd_multiple'],v['shoulder'],v['hand'])==(use,delta,mult,a,b):paired_vals.append(v)
        other=[x for x in paired if (x['cutoffs'],x['shift_pp'],x['shoulder'],x['hand'])==(use,delta,a,b)]
        compact.append(dict(shoulder=a,hand=b,cutoffs=use,shift_pp=delta,sd_multiple=mult,
             mean_pct_gap_min=vals[a]['pct_mean_lower']-vals[b]['pct_mean_upper'],
             mean_mv_gap_min=vals[a]['mv_lower']-vals[b]['mv_upper'],
             paired_mean_pct_gap_min=min(v['mean_gap_pp_min'] for v in other),
             paired_share_gt_min=min(v['larger_share_min'] for v in other),
             paired_mean_mv_gap_min=min(v['lower_mv'] for v in paired_vals),
             paired_mean_mv_gap_max=max(v['upper_mv'] for v in paired_vals)))
    save(out,'voltage_sensitivity',compact)

if __name__=='__main__':
    root,out=inputs()
    run(article(root,13325735),out)
