"""Sensitivity to coupled reference groups. Descriptive projections, no inferred effects."""
from transfer import *
from rank_test import readers
from itertools import combinations

def orth(v,*against):
    h=np.stack(against).T
    residual=v-h @ np.linalg.lstsq(h,v,rcond=None)[0]
    assert np.abs(h.T @ residual).max()<1.e-6
    return residual

def directions(z,slices=None):
    v,u=z
    if slices is None:slices=[list(range(i,i+4)) for i in range(0,12,4)]+[list(range(4)),list(range(4,8))]
    j,k,l,p,q=slices
    ctr,a,b=[u[:,g].mean(1) for g in [j,k,l]]
    loss=v[:,q].mean(1)-v[:,p].mean(1)
    d=a-ctr;t=b-a;m=(a+b)*.5-ctr
    return dict(disease=d,residual=b-ctr,mid=m,treat=t,loss=loss,off_mid=orth(t,m),
               off_both=orth(t,m,loss),off_mean=orth(t,m,loss,np.ones_like(t)))

def slices():
    for n in [3,2]:
        s=[list(combinations(range(i,i+4),n)) for i in [0,4,8,0,4]]
        # Full 4^5 leave-one-out, or all 6^2 split halves of the two affected groups.
        if n==3:
            for t in product(*s):yield 'omit',t
        else:
            for t in product(s[1],s[2]):
                yield 'half', [list(range(4)),*t,list(range(4)),list(range(4,8))]

def interleave(folder,out):
    x,L,pl,f=load(folder,out)
    g,num,z=training(folder,pl,x)
    v=g.sub(g.mean(1),axis=0)
    A=np.stack([v[L[t].dropna()].mean(1).to_numpy() for t in ARMS])
    R=L.dropna()
    C=np.stack([v[R[t]].mean(1).to_numpy() for t in ARMS])
    T=np.array([1,-1,-1,1])
    iso=pd.read_csv(out/'diet_isoforms.csv')
    subset=iso[iso.match].symbol.to_list()
    rows=[];sensitivity=[];contributors=[];vectors={}
    for norm,y in z.items():
        for name,d in directions(y).items():
            w=d/np.abs(d).sum()
            if norm=='MR':vectors[name]=w
            for sel,excluded in [('all',[]),('no_isoforms',subset+['Sln']),('no_500',g.index[np.argsort(-abs(w))[:500]])]:
                temp=w*(~g.index.isin(excluded))
                temp/=np.abs(temp).sum()
                r=pd.Series(temp @ v.to_numpy(),index=x.columns)
                rows.append(dict(norm=norm,axis=name,set=sel,**stat(r,L)))
            if name in ['treat','off_mean','disease'] and norm=='MR':
                part=(T @ A)*w
                for i in np.r_[np.argsort(part)[:25],np.argsort(-part)[:25]]:
                    contributors.append(dict(axis=name,symbol=g.index[i],n_probes=num.iat[i],weight=w[i],
                                      diet_difference=T @ A[:,i],contribution=part[i]))
        data=[]
        for key,s in slices():
            for name,d in directions(y,s).items():
                w=d/np.abs(d).sum()
                data.append(dict(norm=norm,axis=name,sensitivity=key,delta=T @ (A @ w),complete=T @ (C @ w)))
        for (axis,key),h in pd.DataFrame(data).groupby(['axis','sensitivity']):
            sensitivity.append(dict(norm=norm,axis=axis,sensitivity=key,n=len(h),min=h.delta.min(),max=h.delta.max(),
                          positive=(h.delta>0).sum(),complete_min=h.complete.min(),complete_max=h.complete.max(),
                          complete_positive=(h.complete>0).sum()))
    write(out,'diet_directions',rows)
    write(out,'diet_training',sensitivity)
    write(out,'diet_contributions',contributors)
    return pd.DataFrame(vectors,index=g.index)

def panel(B,externalfolder,old,out):
    all_cohorts,pairs=readers(externalfolder,old)
    rows=[]
    for st in all_cohorts(externalfolder,include_fpkm=False):
        shared=B.index.intersection(st.x.index)
        U=B.loc[shared]
        assert len(shared)>5000
        W=U/U.abs().sum()
        targets=pairs(st)
        if st.key=="ar52":targets+=[('ASO','WT')]
        if st.key in ['ar45','bmp']:targets+=[('treated','WT')]
        for a,b in targets:
            for f in [.5,.1,1.]:
                def calc(tag):
                    Y=st.select(tag).loc[shared]
                    v=np.log2(Y.to_numpy()+f)
                    return W.T.to_numpy() @ v
                pos=calc(a);neg=calc(b)
                q=pos.mean(1)-neg.mean(1)
                rows.append(dict(study=st.study,cohort=st.key,kind=st.kind,case=a,base=b,
                    role=('training' if st.key=='ar52' else 'same_study' if st.key in ['ar5','ar26'] else 'uncertain' if st.key in ['ar45','bmp'] else 'other'),
                    n=len(shared),offset=f,**dict(zip(W.columns,q))))
        if st.key=='bmp':break
    assert len(rows)==105
    write(out,'direction_panel',rows)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable checks')
    out=Path(sys.argv[3]) if len(sys.argv)>3 else HERE/'results'
    old=Path(sys.argv[4]) if len(sys.argv)>4 else HERE.parents[1]/'20261218T014001Z'
    B=interleave(Path(sys.argv[1]),out)
    panel(B,Path(sys.argv[2]),old,out)
