"""L13c/e/g. Male comparisons, no re-use within an age match, aggregates only."""
from analyze import *
from scipy.optimize import linear_sum_assignment
FOCUS=['SPINT3','EDDM3B','INSL3','ACRV1','TEX101','KLK3','MSTN','ART3','RGMA','EDA2R','PHOSPHO1','ENPP5','MSMB']


def plus(z):
    x=z[FOCUS].copy()
    for k in FOCUS[:2]:
        x[k+'_relative']=z[k]-z.INSL3
    x['pair_relative']=.5*(x.SPINT3_relative+x.EDDM3B_relative)
    return x


def match(y,k,rng):
    a,b=[y[y.case==j]for j in [1,0]]
    gap=np.abs(a.age.to_numpy()[:,None]-b.age.to_numpy())
    allow=(gap<=k)&(a.plate.to_numpy()[:,None]==b.plate.to_numpy())
    # Large penalty first maximizes the number of eligible pairs. The random
    # term resolves ties to numerical precision. No outcomes enter the matching.
    cost=np.where(allow,gap,100000.)+rng.uniform(size=gap.shape)*1e-10
    i,j=linear_sum_assignment(cost)
    keep=allow[i,j]
    return a.index[i[keep]],b.index[j[keep]]


def matching(y,z,lod,out):
    assert pd.api.types.is_numeric_dtype(y.age) and y.age.notna().all()
    vals=[]
    plates=[]
    r=np.random.default_rng(75511)
    u=y[(y.sex=='Male')&(y.split!='External_Set_1')]
    levels=plus(z)
    capped=plus(z.where(z>=lod,lod))
    for g,h in [('All',u),('Healthy',u[u.diagnosis!='Neurological_control']),
                ('Neurological',u[(u.diagnosis!='Healthy_control')&(u.tube=='EDTA')]),
                ('Heparin',u[u.tube=='HEPARIN']),('EDTA',u[u.tube=='EDTA'])]:
        for gap in [0,2,5,10]:
            indices=[match(h,gap,r)for j in range(250)]
            a,b=indices[0]
            n=len(a)
            if n<10:continue
            assert len(set(a)|set(b))==2*n and (y.loc[a].plate.values==y.loc[b].plate.values).all()
            distances=y.loc[a].age.values-y.loc[b].age.values
            assert max(abs(distances))<=gap
            for frame,tag in [(levels,'raw'),(capped,'floor')]:
                d=frame.loc[a].values-frame.loc[b].values
                test=stats.ttest_1samp(d,0)
                ci=test.confidence_interval()
                left=d.sum(axis=0)-d
                ws=(d>0).sum(axis=0)
                nz=(d!=0).sum(axis=0)
                areas=[stats.binomtest(s,t).pvalue if t else 1 for s,t in zip(ws,nz)]
                alt=np.stack([(frame.loc[c].values-frame.loc[v].values).mean(axis=0)for c,v in indices])
                info=pd.DataFrame(dict(control=g,gap=gap,n=n,method=tag,plates=h.loc[a].plate.nunique(),
                            mean_agediff=distances.mean(),mae=abs(distances).mean(),mean=d.mean(axis=0),
                            low=ci.low,high=ci.high,p=test.pvalue,median=np.median(d,axis=0),
                            wins=ws,sign_p=areas,leave_pair_keeps_sign=(left*d.mean(axis=0)>0).sum(axis=0),
                            mean_min=alt.min(axis=0),mean_max=alt.max(axis=0)),index=frame.columns)
                vals.append(info)
        for pl,v in h.groupby('plate'):
            if len(set(v.case))!=2:continue
            a=levels.loc[v.index[v.case==1]].values
            b=levels.loc[v.index[v.case==0]].values
            areas=stats.mannwhitneyu(a,b,axis=0).statistic/(len(a)*len(b))
            plates.append(pd.DataFrame(dict(control=g,generic=pl,pairs=len(a)*len(b),concordant=areas*len(a)*len(b),
                         diff=a.mean(axis=0)-b.mean(axis=0)),index=levels.columns))
    a=pd.concat(vals).rename_axis('assay').reset_index()
    b=pd.concat(plates).rename_axis('assay').reset_index()
    g=b.groupby(['assay','control'])
    c=g.agg(plates=('generic','count'),positive=('diff',lambda x:sum(x>0)),pairs=('pairs','sum'),
                         unclipped=('concordant','sum'),plate_mean=('diff','mean')).reset_index()
    c['auc_plate']=c.unclipped/c.pairs
    c=c.drop(columns='unclipped')
    c.to_csv(out/'plate.csv',index=False,float_format='%.7g')
    keep=FOCUS[:5]+['SPINT3_relative','EDDM3B_relative','pair_relative']
    public=a[a.assay.isin(keep)&((a.method=='raw')|(a.gap==5))]
    public.to_csv(out/'matched.csv',index=False,float_format='%.7g')
    print(public[(public.gap==5)&(public.method=='raw')&public.assay.isin(FOCUS[:3]+['pair_relative'])][
        ['assay','control','n','mean_agediff','mae','mean','low','high','median','wins','mean_min','mean_max']].round(3).to_string(index=False))
    print(c[(c.control=='All')&c.assay.isin(keep)].round(3).to_string(index=False))


def controls(y,z,lod,out):
    z1,z2=plus(z),plus(z.where(z>=lod,lod))
    rows=[]
    for split in ['Training','Testing','Pooled','External_Set_1']:
        f=y.split.eq(split)if split!='Pooled'else y.split.isin(['Training','Testing'])
        m=y[f&y.sex.eq('Male')]
        for g,h in [('All',m),('Healthy',m[m.diagnosis!='Neurological_control']),
          ('Neurological',m[(m.diagnosis!='Healthy_control')&(m.tube=='EDTA')]),
          ('Heparin',m[m.tube=='HEPARIN']),('EDTA',m[m.tube=='EDTA'])]:
            if split=='External_Set_1' and g!='All':continue
            n=int(h.case.sum()); nc=len(h)-n
            if min(n,nc)<10:continue
            for x,t in [(z1,'raw'),(z2,'floor')]:
                base='age'+('_split'if split=='Pooled'else '')
                for adj in ['raw',base,base+'_plate',base+'_plate_quadratic',base+'_tube']:
                    if adj.endswith('_tube')and g not in ['All','Healthy']:continue
                    r=fit(h,x,adj)
                    if r is None:continue
                    if t=='floor' and adj!=base+'_plate':continue
                    rows.append(r.assign(split=split,control=g,scale=t,model=adj,cases=n,controls=nc))
    a=pd.concat(rows).rename_axis('assay').reset_index()
    # Keep all focal estimates for the main model. For sensitivity output use the
    # three primary targets and their combined relative contrast.
    main=a.model.isin(['age_plate','age_split_plate'])&(a.scale=='raw')
    p=a[((a.split=='External_Set_1')&(a.model=='age_tube')&(a.control=='All'))|(main&((a.control=='All')|(a.split=='Pooled')))|
             ((a.split=='Pooled')&a.assay.isin(FOCUS[:3]+['pair_relative']))]
    p.to_csv(out/'adjusted.csv',index=False,float_format='%.7g')
    print(a[main&(a.split=='Pooled')&a.assay.isin(FOCUS[:3]+['pair_relative'])][[
          'assay','control','cases','controls','beta','se','p','lo','hi']].round(3).to_string(index=False))
    # Within-group rank correlations. Residualize ranks on age ranks, plate and split.
    cc=[]
    for group in ['ALS','Healthy_control','Neurological_control']:
        for tube in ['All','EDTA','HEPARIN']:
            sel=y[(y.split!='External_Set_1')&(y.sex=='Male')&(y.diagnosis==group)]
            if tube!='All':sel=sel[sel.tube==tube]
            if len(sel)<15:continue
            cols=FOCUS
            r=z.loc[sel.index,cols].rank()
            x=np.column_stack([sel.age.rank(),sel.split.eq('Testing'),pd.get_dummies(sel.plate,dtype=float)])
            res=pd.DataFrame(r.values-x @ np.linalg.pinv(x) @ r.values,columns=cols)
            for k,m in [('INSL3','SPINT3'),('INSL3','EDDM3B'),('SPINT3','EDDM3B'),
                        ('INSL3','ACRV1'),('INSL3','TEX101'),('INSL3','KLK3'),('INSL3','ART3'),('INSL3','MSTN')]:
                cc.append(dict(group=group,tube=tube,n=len(sel),a=k,b=m,r=r[k].corr(r[m]),
                         partial=res[k].corr(res[m])))
    cc=pd.DataFrame(cc)
    cc.to_csv(out/'correlations.csv',index=False,float_format='%.7g')
    print(cc[cc.tube.eq('All')&cc.b.isin(['SPINT3','EDDM3B'])].round(3).to_string(index=False))


if __name__=='__main__':
    f,out=sys.argv[1:]
    y,z,lod=load(f)
    controls(y,z,lod,Path(out))
    matching(y,z,lod,Path(out))
