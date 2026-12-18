"""B02. Identification regions over possible assignments of plotted values to mice.
No synthetic configuration is asserted to be the original grouping.
"""
from common import *

def triples(total):
    # Exhaustive sorted integer mouse counts, three mice each contributing 100 NMJs.
    return np.array([(i,j,total-i-j) for i in range(101) for j in range(i,101)
                     if j<=total-i-j<=100],int)

def full_bounds(t,c):
    x=triples(t);y=triples(c)
    # Each row is feasible: non-full counts can always be split to match the other bin totals.
    # Given 3+3, all equal-size label permutations with a swap of 0,1,2,3 mice are possible.
    # Two-sided tail for a positive total gap >100 pp contains only the all-treated triple
    # and triples obtained by a single swap y_j >= x_i, plus complementary triples.
    assert t-c>100
    pmin,pmax=1.,0.;wmin,wmax=1.,0.
    for u in x:
        le=(u[:,None]<=y[:,None,:]).sum(axis=(1,2))
        gt=(u[:,None]>y[:,None,:]).sum(axis=(1,2))
        eq=(u[:,None]==y[:,None,:]).sum(axis=(1,2))
        p=.1*(1+le)
        win=(gt+.5*eq)/9
        pmin=min(pmin,p.min());pmax=max(pmax,p.max())
        wmin=min(wmin,win.min());wmax=max(wmax,win.max())
    vx=x.var(axis=1,ddof=1);vy=y.var(axis=1,ddof=1)
    def spread(v,z):
        return dict(minimum_variance_allocation=v[z.argmin()].tolist(),maximum_variance_allocation=v[z.argmax()].tolist())
    return dict(possible_treated_triples=len(x),possible_vehicle_triples=len(y),possible_pairs=len(x)*len(y),
      treated=spread(x,vx),vehicle=spread(y,vy),mean_gap_pp=(t-c)/3,
      median_gap_min_pp=x[:,1].min()-y[:,1].max(),median_gap_max_pp=x[:,1].max()-y[:,1].min(),
      min_pairwise_superiority_half_ties=wmin,max_pairwise_superiority_half_ties=wmax,
      permutation_p_min=pmin,permutation_p_max=pmax,
      se_min_pp=math.sqrt((vx.min()+vy.min())/3),se_max_pp=math.sqrt((vx.max()+vy.max())/3),
      min_gap_remove_one_treated_pp=x[:,:2].mean(1).min()-c/3,
      min_gap_remove_one_vehicle_pp=t/3-y[:,1:].mean(1).max(),
      min_gap_remove_one_each_pp=x[:,:2].mean(1).min()-y[:,1:].mean(1).max())

def cont_nmj(t,c):
    # For equal n per mouse, sorted adjacent blocks maximize between-mouse dispersion by majorization.
    b=[np.sort(v).reshape(3,100).mean(axis=1) for v in [t,c]]
    alt=[np.sort(v).reshape(100,3).mean(axis=0) for v in [t,c]]
    x,y=b
    def se(u):return math.sqrt(sum(v.var(ddof=1) for v in u)/3)
    return dict(mean_gap_pp=t.mean()-c.mean(),
       largest_SE_pp=se(b),consecutive_blocks_example_pp=[e.tolist() for e in b],
       interleaved_example_SE_pp=se(alt),interleaved_example_means_pp=[e.tolist() for e in alt],
       min_gap_remove_one_treated_pp=x[:2].mean()-c.mean(),
       min_gap_remove_one_vehicle_pp=t.mean()-y[1:].mean(),
       min_gap_remove_one_each_pp=x[:2].mean()-y[1:].mean())

def extreme(v,minfib):
    v=np.sort(np.asarray(v));n=len(v)
    out=[]
    for z in [v,v[::-1]]:
        parts=[z[:minfib],z[minfib:2*minfib],z[2*minfib:]]
        out.append({'n':[len(b) for b in parts],'means':[b.mean() for b in parts],
                    'equal_mouse_mean':np.mean([b.mean() for b in parts])})
    return dict(minimum=out[0],maximum=out[1])

def fiber_limits(v,minfib,caps,direction):
    """All ordered sizes (a,b,d). Assign consecutive sorted blocks.
    For a linear objective over mouse means, order the 3 blocks by its per-fiber weights.
    Enumerating ordered sizes therefore attains both the extreme mean and leave-one mean.
    For variance, a convex function on the mean-vector polytope, a maximizing vertex is
    exposed by some linear functional. Thus sorted blocks in some order attain the maximum.
    """
    z=np.sort(v)[::direction];n=len(z);prefix=np.r_[0,np.cumsum(z)]
    targets={r:[(float('inf'),None)]*3 for r in caps}
    for a in range(minfib,n-2*minfib+1):
        b=np.arange(minfib,n-a-minfib+1);d=n-b-a
        means=np.array([np.repeat(prefix[a]/a,len(b)),(prefix[a+b]-prefix[a])/b,(prefix[n]-prefix[a+b])/d])
        r=np.maximum(np.maximum(a,b),d)/np.minimum(np.minimum(a,b),d)
        obj=np.array([direction*means.mean(axis=0),direction*means[:2].mean(axis=0),-means.var(axis=0,ddof=1)])
        for cap in caps:
            ix=np.flatnonzero(r<=cap)
            if not len(ix):continue
            for j,k in enumerate(ix[np.argmin(obj[:,ix],axis=1)]):
                if obj[j,k]<targets[cap][j][0]:
                    targets[cap][j]=(obj[j,k],dict(sizes=[a,int(b[k]),int(d[k])],means=means[:,k].tolist()))
    return targets

def nmj_sensitivity(a,x,y):
    thresholds=np.unique(np.r_[0.,x,y,100.])
    def evaluate(c):
        t=int((x>c).sum());v=int((y>c).sum())
        return dict(threshold=c,treated_positive=t,vehicle_positive=v,
               mean_gap_pp=(t-v)/3, min_pair_deletion_gap_pp=(max(0,t-100)-min(200,v))/2)
    write(a,'B02_threshold_grid',[evaluate(c) for c in range(0,101,5)])
    bands=[]
    for cutoff in [0,100]:
        previous=False
        for c in thresholds:
            r=evaluate(c);ok=r['treated_positive']-r['vehicle_positive']>cutoff
            if ok and not previous:start=c
            if previous and not ok:bands.append(dict(count_gap_strictly_greater_than=cutoff,
                            threshold_lower_inclusive=start,threshold_upper_exclusive=c))
            previous=ok
    write(a,'B02_threshold_bands',bands)
    sensitivity=[]
    for lower in [100,99,98,97,96,95,90,85,80,75,67]:
        # Keep 300 total and three mice. Let every mouse contribute at least 'lower'.
        u=fiber_limits((x>50).astype(float)*100,lower,[float('inf')],1)[float('inf')]
        v=fiber_limits((y>50).astype(float)*100,lower,[float('inf')],-1)[float('inf')]
        sensitivity.append(dict(min_n_per_mouse=lower,max_n_per_mouse=300-2*lower,
            min_full_mean_gap_pp=u[0][0]+v[0][0],min_full_drop_one_each_gap_pp=u[1][0]+v[1][0]))
    write(a,'B02_count_imbalance',sensitivity)

def main(a):
    w=src_table(a)
    z=arr(w,'4C');u=arr(w,'3B, 3C')
    assert all(np.all(v[1:]>=v[:-1]) for v in z+u)
    assert all(len(v)==300 and not np.any(np.isin(v,[20,50])) for v in z)
    assert list(map(len,u))==[825,1254,1568]
    bins=[[int((v>50).sum()),int(((v>20)&(v<50)).sum()),int((v<20).sum())] for v in z]
    assert np.array_equal(np.array(bins).T,w['Fig. 4D'].iloc[7:10,1:4].values)
    out={'full_NMJ':full_bounds(bins[2][0],bins[1][0]),'continuous_NMJ':cont_nmj(z[2],z[1])}
    nmj_sensitivity(a,z[2],z[1])
    checks=[]
    for s,vs,reported in [('Fig. 4C',z,82.),('Fig. 3B, 3C',u,424.7)]:
        for label,v in zip(['WT','vehicle mutant','treated mutant'],vs):
            checks.append(dict(source=s,group=label,published_F=reported,
                    pooled_F=stats.f_oneway(*vs).statistic,number_measured=len(v),
                    pooled_mean=v.mean(),pooled_median=np.median(v),min=v.min(),max=v.max(),
                    **(dict(full=int((v>50).sum()),partial=int(((v>20)&(v<50)).sum()),denervated=int((v<20).sum())) if s=='Fig. 4C' else {})))
    write(a,'B02_pooled_checks',checks)
    for m in [100,101]:
        e={k:extreme(v,m) for k,v in zip(['WT','vehicle','treated'],u)}
        e['min_equal_mouse_gap']=e['treated']['minimum']['equal_mouse_mean']-e['vehicle']['maximum']['equal_mouse_mean']
        e['max_equal_mouse_gap']=e['treated']['maximum']['equal_mouse_mean']-e['vehicle']['minimum']['equal_mouse_mean']
        out['fiber_min_'+str(m)]=e
    caps=[1.01,1.25,1.5,2.,3.,4.,6.,8.,12.,float('inf')]
    x=fiber_limits(u[2],101,caps,1);y=fiber_limits(u[1],101,caps,-1)
    rows=[]
    for cap in caps:
        t,v=x[cap],y[cap]
        rows.append(dict(largest_smallest_count_ratio_cap=cap,min_treated_mean=t[0][0],max_vehicle_mean=-v[0][0],
                  min_equal_mouse_gap=t[0][0]+v[0][0],min_gap_drop_one_treated=t[1][0]+v[0][0],
                  min_gap_drop_one_vehicle=t[0][0]+v[1][0],min_gap_drop_one_per_arm=t[1][0]+v[1][0],
                  maximum_between_mouse_SE=math.sqrt((-t[2][0]-v[2][0])/3)))
    assert np.allclose(rows[-1]['min_equal_mouse_gap'],out['fiber_min_101']['min_equal_mouse_gap'])
    out['max_fiber_SE_example']=[x[caps[-1]][2][1],y[caps[-1]][2][1]]
    write(a,'B02_fiber_size_sensitivity',rows)
    savejson(a,'B02_identification',out)
    print('B02 verified: sorted-value bounds agree with exhaustive ordered-size search.')
if __name__=='__main__':main(args())
