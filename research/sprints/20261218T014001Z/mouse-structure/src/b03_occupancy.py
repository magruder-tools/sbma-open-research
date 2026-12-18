"""B03. Analytical equal-depth detection control, 500 corrected UMIs per retained nucleus."""
from b03_axes import *
from scipy.special import gammaln

def count_functionals(x,ix,target):
    # E[detect at fixed count depth] = 1 - choose(L-c,target) / choose(L,target).
    # Avoid overflow by evaluating log factorial differences within each count library.
    expr=np.zeros((3,x.shape[1]),float)
    for start in range(0,len(ix),300):
        cells=ix[start:start+300];z=x[cells]
        L=np.asarray(z.sum(axis=1)).ravel().astype(float);assert min(L)>=target
        N=np.repeat(L,np.diff(z.indptr));c=z.data.astype(float)
        log0=np.repeat(gammaln(L-target+1)-gammaln(L+1),np.diff(z.indptr))
        log0+=gammaln(N-c+1)-gammaln(N-c-target+1)
        prob=np.where(N-c<target,1.,-np.expm1(log0))
        assert np.all(prob>=-1.e-8) and np.all(prob<=1.+1.e-8)
        frac=c/N
        for h,v in enumerate([prob,frac*1.e6,np.sqrt(frac*1.e6)]):
            expr[h]+=np.bincount(z.indices,weights=v,minlength=z.shape[1])
    return expr/len(ix)
def main(a):
    d,genes=readmeta(a);p=a.inputs/'b03';rows=[];tech=[]
    target=min(500,int(d.corrected_umi.min()));assert target==500
    for typ in sorted(d.type.unique()):
        f=p/(typ+'.npz')
        if not f.exists():continue
        v,x=readtype(a,d,typ)
        ids,g,b=setup(v);nw=weight(g);sizes=np.array(list(map(len,b)))
        libs={k:count_functionals(x,r.index.values,target) for k,r in v.groupby('batch')}
        weights=v.groupby('batch').size().to_dict()
        data=[]
        for mouse in ids:
            keys=list(v.batch[v.mouse==mouse].unique())
            data.append(np.average([libs[k] for k in keys],axis=0,weights=[weights[k] for k in keys]))
        e=np.asarray(data)
        (p/'per').mkdir(exist_ok=True)
        np.savez_compressed(p/'per'/(typ+'.npz'),detection=e[:,0,:],linear=e[:,1,:])
        assert np.allclose(e[:,2,:],np.load(f)['cell'],atol=1.e-5)
        cpm=normalize(np.load(f)['counts'])
        masks=filter_genes(cpm,genes)
        prefix=dict(cell=typ,complete5=bool(len(ids)==18 and sizes.min()>=5))
        for h,tr in enumerate(['detection500','linear_CPM_cell','sqrt_cell']):
            z=e[:,h,:]
            for feat in ['detected','half_exclude_top20_mt_ribo']:
                sel=masks[feat]
                z0=z[:,sel]
                r={**prefix,'transform':tr,'features':feat,'n_genes':int(sel.sum()),
                   **summary(gram(z0),nw),**runaxis(z0,g,ids)}
                rows.append(r)
            # Technical difference and reference shifts involve distinct animals.
            age_w=z[g=='52_W'].mean(0)-z[g=='26_W'].mean(0)
            age_m=z[g=='52_M'].mean(0)-z[g=='26_M'].mean(0)
            single=z[g=='52_M'].mean(0)-z[np.isin(ids,singles)].mean(0)
            for m,suffix in pairmap.items():
                if m not in libs or suffix not in libs:continue
                r=libs[m][h]-libs[suffix][h]
                tech.append({**prefix,'transform':tr,'mouse':m,
                    'dot_WT_age':r@age_w/len(r),'dot_M_age':r@age_m/len(r),
                    'dot_single_M_minus_T':r@single/len(r),
                    'cos_single_M_minus_T':r@single/(np.linalg.norm(r)*np.linalg.norm(single))})
        print(typ,'complete',flush=True);del x
    write(a,'B03_per_nucleus',rows);write(a,'B03_within_mouse',tech)
    out=[]
    for (tr,feat),q in pd.DataFrame(rows).groupby(['transform','features']):
        for subset,w in [('evaluable',q),('complete5',q[q.complete5])]:
            row=dict(transform=tr,features=feat,subset=subset,n=len(w))
            for m in ['Y_pair','Y_U','WT_age_U','G_U','common_alignment','excess_alignment','disease_alignment','disease_norm2']:
                row[m+'_positive']=int((w[m]>0).sum())
            out.append(row)
    write(a,'B03_per_nucleus_summary',out)
if __name__=='__main__':main(args())
