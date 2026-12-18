"""B03. Post hoc held-out checks, avoiding a feature list learned from the test animals.
Two untreated mutants and two WT mice train, one of each is held out, all treated mice test.
No cell labels, normalization weights or expression corrections are re-estimated.
"""
from b03_core import *
KS=[50,200,1000]
def folds(z,t):
    t=np.asarray(t,int);w=np.setdiff1d(np.arange(6),t)
    out={n:[] for n in KS}
    for i,j in itertools.product(t,w):
        # Training means use just two different animals per genotype. No treated data enter this step.
        v=z[t[t!=i]].mean(0)-z[w[w!=j]].mean(0)
        ix=np.argsort(-np.abs(v),kind="stable")[:max(KS)]
        for n in KS:
            f=ix[:n];u=v[f]/np.linalg.norm(v[f])
            # Test animal projections relative to the held-out WT mouse.
            a=(z[i,f]-z[j,f])@u
            m=(z[6:,f]-z[j,f])@u
            b=a-m.mean()
            out[n].append((a,b,a-b,float(abs(a)-abs(a-b))))
    return {k:np.array(rows) for k,rows in out.items()}
def main(a):
    d,_=readmeta(a);curves=[];perms=[];obs=None
    for typ in sorted(d.type.unique()):
        f=a.inputs/'b03'/(typ+'.npz')
        if not f.exists():continue
        data=np.load(f);ids,g,sizes=data['ids'],data['groups'],data['sizes']
        all_old=np.flatnonzero(np.isin(g,['52_M','52_W']));treated=np.flatnonzero(g=='52_ASO')
        assert len(all_old)==6
        slots=np.r_[all_old,treated];truth=tuple(np.flatnonzero(g[all_old]=='52_M'))
        if obs is None:obs=(list(ids[all_old]),truth)
        assert obs==(list(ids[all_old]),truth)
        for tr,z in [('sqrt_cell',data['cell'].astype(float)),('log_CPM',np.log2(1.+normalize(data['counts'])))]:
            for assign in itertools.combinations(range(6),3):
                q=folds(z[slots],assign)
                for k,r in q.items():
                    a1,b,c,gain=r.T
                    row=dict(cell=typ,complete5=bool(len(ids)==18 and sizes.min()>=5),
                             transform=tr,k=k,untreated_discrimination=a1.mean(),positive_folds=int((a1>0).sum()),
                             treated_displacement=b.mean(),positive_treatment_folds=int((b>0).sum()),
                             treated_relative_to_WT=c.mean(),mean_absolute_gap_gain=gain.mean(),
                             closer_to_WT_folds=int((gain>0).sum()))
                    if assign==truth:curves.append(row)
                    perms.append(dict(**row,assignment=''.join(map(str,assign)),observed=assign==truth))
        print(typ,'complete',flush=True)
    write(a,'B03_heldout',curves)
    frame=pd.DataFrame(perms);results=[];null=[]
    for (tr,k),q in frame.groupby(['transform','k']):
        for subset,w in [('evaluable',q),('complete5',q[q.complete5])]:
            z=w[w.observed]
            v=w.groupby(['assignment','observed']).agg(positive=('untreated_discrimination',lambda x:int((x>0).sum())),
                      mean=('untreated_discrimination','mean'),median=('untreated_discrimination','median')).reset_index()
            assert len(v)==20
            for col in ['positive','mean','median']:
                v[col+'_tail']=v[col]>=v.loc[v.observed,col].iloc[0]-1.e-9
            null.append(v.assign(transform=tr,k=k,subset=subset))
            results.append(dict(transform=tr,k=k,subset=subset,n=len(z),
                      n_discriminate=int((z.untreated_discrimination>0).sum()),n_discriminate_all_folds=int((z.positive_folds==9).sum()),
                      n_discriminate_at_least_7=int((z.positive_folds>=7).sum()),
                      n_displacement_positive=int((z.treated_displacement>0).sum()),
                      n_both_positive=int(((z.untreated_discrimination>0)&(z.treated_displacement>0)).sum()),
                      n_mean_absolute_gap_gain=int((z.mean_absolute_gap_gain>0).sum()),
                      n_both_discriminate_and_gain=int(((z.untreated_discrimination>0)&(z.mean_absolute_gap_gain>0)).sum()),
                      n_discrimination_permutation_ge_20=int(v.positive_tail.sum()),
                      mean_discrimination_permutation_ge_20=int(v.mean_tail.sum()),median_discrimination_permutation_ge_20=int(v.median_tail.sum())))
    write(a,'B03_heldout_summary',results);write(a,'B03_heldout_permutations',pd.concat(null))
if __name__=='__main__':main(args())
