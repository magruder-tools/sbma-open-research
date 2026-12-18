"""B03. Exploratory cross-group direction and diagnostic checks. No gene selection by outcome."""
from b03_core import *
singles=['4111','4117','4154']
replicates=['4534','4556','4568']
pairmap={'4534':'34-2','4556':'56-2','4568':'68-2'}
def axes(k,nw):
    # Off-diagonal animal cross-products, including subtraction of the shared old mutant noise.
    n,w=nw
    dot=w@k @ w.T
    d=np.diag(dot)
    adj=dot.copy();np.fill_diagonal(adj,d+(d-w @ np.diag(k))/(n-1))
    ik=np.eye(5)
    r=ik[M]-ik[T] # points from treated to mutant, i.e., the pattern lost with treatment
    m=ik[M]-ik[Y];wt=ik[W]-ik[V];s=m-wt;dq=ik[M]-ik[W]
    def product(a,b):return a@adj@b
    return dict(common_alignment=product(r,wt),mutant_age_alignment=product(r,m),
        excess_alignment=product(r,s),disease_alignment=product(r,dq),
        common_norm2=product(wt,wt),excess_norm2=product(s,s),disease_norm2=product(dq,dq),
        shift_norm2=product(r,r),gain=2*product(r,dq)-product(r,r))
def runaxis(z,g,ids):
    nw=weight(g);k=gram(z);result=axes(k,nw)
    assert np.isclose(result['gain'],summary(k,nw)['G_U'])
    assert np.isclose(result['disease_alignment'],summary(k,nw)['projection_U'])
    rows=[]
    for j in range(len(g)):
        r=np.arange(len(g))!=j
        nw2=weight(g[r])
        if nw2 is not None: rows.append(axes(k[r][:,r],nw2))
    for name in ['common_alignment','excess_alignment','disease_alignment','excess_norm2','disease_norm2','gain']:
        a=[r[name] for r in rows]
        if a:result.update({name+'_loo_min':min(a),name+'_loo_max':max(a)})
    for name,include in [('single',singles),('repeat',replicates)]:
        ok=(g!='52_ASO')|np.isin(ids,include)
        nw2=weight(g[ok])
        if nw2 is not None:
            sub=axes(k[ok][:,ok],nw2)
            for m in ['common_alignment','excess_alignment','disease_alignment','gain']:
                result[name+'_'+m]=sub[m]
    return result
def main(a):
    d,genes=readmeta(a);p=a.inputs/'b03';result=[];technical=[]
    for typ in sorted(d.type.unique()):
        f=p/(typ+'.npz')
        if not f.exists():continue
        data=np.load(f);ids,g,sizes=data['ids'],data['groups'],data['sizes']
        cnt=data['counts'];cpm=normalize(cnt);cell=data['cell'].astype(float)
        prefix=dict(cell=typ,complete5=bool(len(ids)==18 and sizes.min()>=5))
        for tr,z in [('log_CPM',np.log2(1.+cpm)),('sqrt_cell',cell)]:
            for feat,sel in filter_genes(cpm,genes).items():
                axis=runaxis(z[:,sel],g,ids)
                result.append({**prefix,'transform':tr,'features':feat,**axis})
        v,x=readtype(a,d,typ)
        # Label suffixes are same-animal technical library identifiers, not acquisition dates.
        wt_age=cell[g=='52_W'].mean(0)-cell[g=='26_W'].mean(0)
        mut_age=cell[g=='52_M'].mean(0)-cell[g=='26_M'].mean(0)
        mut_dis=cell[g=='52_M'].mean(0)-cell[g=='52_W'].mean(0)
        for id1,id2 in pairmap.items():
            first=np.flatnonzero(v.batch.values==id1);second=np.flatnonzero(v.batch.values==id2)
            if not len(first) or not len(second):continue
            aa,bb=percell_aggregate(x,[first,second])
            z=aa-bb
            technical.append({**prefix,'mouse':id1,'n_first':len(first),'n_suffix2':len(second),
              'dot_WT_age':z@wt_age/len(z),'dot_mutant_age':z@mut_age/len(z),
              'dot_old_disease':z@mut_dis/len(z),'cosine_WT_age':z@wt_age/(np.linalg.norm(z)*np.linalg.norm(wt_age))})
        del x
    write(a,'B03_axes',result)
    write(a,'B03_library_pairs',technical)
    z=pd.DataFrame(result);out=[]
    for (tr,feat),q in z.groupby(['transform','features']):
        for subset,v in [('evaluable',q),('complete5',q[q.complete5])]:
            row=dict(transform=tr,features=feat,subset=subset,n=len(v))
            for m in ['common_alignment','excess_alignment','disease_alignment','excess_norm2','disease_norm2','gain']:
                row[m+'_positive']=int((v[m]>0).sum())
                row[m+'_positive_all_LOO']=int((v[m+'_loo_min']>0).sum())
                row[m+'_negative_all_LOO']=int((v[m+'_loo_max']<0).sum())
            for m in ['common_alignment','excess_alignment','disease_alignment','gain']:
                ok=v['single_'+m].notna()&v['repeat_'+m].notna()
                row[m+'_split_eligible']=int(ok.sum())
                row[m+'_positive_both_splits']=int(((v['single_'+m]>0)&(v['repeat_'+m]>0)).sum())
            out.append(row)
    write(a,'B03_axes_summary',out)
    b=np.load(p/'ambient.npz')
    ids=np.sort(d.mouse.unique())
    means=np.array([np.mean([b['ambient_expression-'+k] for k in d.batch[d.mouse==i].unique()],axis=0) for i in ids])
    g=d.groupby('mouse').group.first().reindex(ids).values
    profiles=[]
    for label,z in [('sqrt_ambient',np.sqrt(normalize(means))),('log_ambient',np.log2(1.+normalize(means)))]:
        k=gram(z);nw=weight(g)
        profiles.append(dict(transform=label,**summary(k,nw),**loo(k,g),**runaxis(z,g,ids)))
    write(a,'B03_ambient',profiles)
if __name__=='__main__':main(args())
