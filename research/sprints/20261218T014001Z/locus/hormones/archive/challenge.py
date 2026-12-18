"""L12j/k. Post hoc challenges to specificity and robustness of paired changes."""
from paired import *

TARGETS=FOCUS+['EDDM3B','REN']


def positions(meta,pair):
    loc=meta.WellID
    x=pd.DataFrame({'row':loc.str[0].map(ord)-64,'col':loc.str[1:].astype(int)})
    x['rim']=((x.row==1)|(x.row==8)|(x.col==1)|(x.col==12)).astype(int)
    r=x.loc[pair[1]].to_numpy()-x.loc[pair[0]].to_numpy()
    return r


def adjust(v,design):
    X=np.column_stack((np.ones(len(v)),design))
    assert np.linalg.matrix_rank(X)==X.shape[1]
    A=np.linalg.pinv(X)
    est=A @ v.values
    e=v.values-X @ est
    h=np.diag(X @ A)
    # HC3 SE. Linear position terms are sensitivity analyses only.
    se=np.sqrt(((e*(A[0,:]/(1-h))[:,None])**2).sum(axis=0))
    return pd.DataFrame(dict(mean=est[0],se=se),index=v.columns)


def challenges(meta,pairs,d,x,z,v,out):
    position={}
    results=[]
    allv={}
    for arm,pair in pairs.items():
        position[arm]=positions(meta,pair)
        print(arm,'mean position diff row col rim',position[arm].mean(axis=0))
    name_to_code={k:r for r,k in x.label.items()}
    index=[k for k in TARGETS if k in z]
    warn=set(d.loc[d.AssayQC!='PASS','OlinkID'])
    print('warning among controls',sum(name_to_code[k] in warn for k in index))
    q=matrix(d,x,'Count')
    # An unadjusted read-count log contrast provides a different technical scale.
    # Never treat it as an equivalent measurement.
    l2=np.log2(q+1)
    ext=matrix(d,x,'ExtNPX')
    background=[k for k in z if k not in TARGETS+panel() and name_to_code[k] not in warn]
    print('background',len(background))
    for i,arm in enumerate(ARMS):
        a=v[arm]
        b=a[background].median(axis=1)
        print(arm,'median of person medians',np.median(b),'n down',(b<0).sum())
        p=pairs[arm]
        r=position[arm]
        tab={
            'NPX':contrast(a)[['mean','se']],
            'subtract_median':contrast(a.sub(b,axis=0))[['mean','se']],
            'linear_row_col':adjust(a,r[:,:2]),
            'row_col_rim':adjust(a,r),
            'ExtNPX':contrast(changes(ext,p))[['mean','se']],
            'log2_count_plus_1':contrast(changes(l2,p))[['mean','se']]}
        allv[arm]=tab
        for method,w in tab.items():
            s=w.loc[index].copy()
            s['arm'],s['method']=arm,method
            results.append(s)
    for method,c in allv['CPA'].items():
        b=allv['SPIRO'][method]
        diff=pd.DataFrame(dict(mean=c['mean']-b['mean'],se=np.sqrt(c.se**2+b.se**2))).loc[index]
        diff['arm']='CPA_minus_SPIRO'
        diff['method']=method
        results.append(diff)
    pd.concat(results).rename_axis('protein').reset_index().to_csv(Path(out)/'sensitivity.csv',index=False,float_format='%.7g')
    # Cross-run controls, no individual sample results. Exclude failed negative controls pairwise.
    ctr=[]
    for tp in ['NEGATIVE_CONTROL','PLATE_CONTROL','SAMPLE_CONTROL']:
        table=meta[meta.SampleType==tp]
        avg=[z.loc[table.index[table.file==i]].mean()for i in [0,1]]
        gap=avg[1]-avg[0]
        for k in index:
            ctr.append(dict(control=tp,name=k,run2_minus_run1=gap[k],n_finite=gap.notna().sum(),
                         percentile=gap.rank(pct=True)[k],median_abs=abs(gap).median()))
    pd.DataFrame(ctr).to_csv(Path(out)/'technical.csv',index=False,float_format='%.7g')
    # Compare the two fields with apparent reruns to their counterparts and all
    # possible replacements across a clean non-panel background. One pair only.
    ex=meta[meta.arm.fillna('').str.startswith('CPA')&(meta.file==1)].index
    orig=[k.rsplit('_',1)[0] for k in ex]
    mat=z.loc[meta.index[meta.is_subject],background]
    mat=mat.sub(mat.median(),axis=1).div(mat.std(),axis=1)
    scores=mat.T.corr().loc[ex,meta[meta.is_subject&(meta.file==0)].index]
    got=[scores.loc[r,k]for r,k in zip(ex,orig)]
    print('repeat names, median correlation',np.median(got),
       'number closest',sum(scores.loc[r].idxmax()==k for r,k in zip(ex,orig)))
    print('other file median r',np.median(scores.drop(columns=orig).values))
    return background


def correlations(v,bg,out):
    ref=['INSL3','SPINT3','PRL','EDDM3B']
    targets=['ART3','MSTN','RGMA','EDA2R','PHOSPHO1']
    rows=[]
    for arm,u in v.items():
        for adj in [False,True]:
            y=u if not adj else u.sub(u[bg].median(axis=1),axis=0)
            yr=y.rank()
            yr=(yr-yr.mean())/yr.std()
            for k in ref:
                rs=(yr.T @ yr[k])/(len(y)-1)
                ra=rs.drop(index=k)
                prob=2*stats.t.sf(abs(ra)*np.sqrt((len(y)-2)/(1-ra**2)),len(y)-2)
                q=pd.Series(stats.false_discovery_control(prob),index=ra.index)
                for gene in targets+[g for g in ref if g!=k]:
                    r=stats.spearmanr(y[k],y[gene]).statistic
                    assert abs(ra[gene]-r)<1e-10
                    left=[stats.spearmanr(y[k].drop(i),y[gene].drop(i)).statistic for i in y.index]
                    rows.append(dict(arm=arm,centered=adj,predictor=k,target=gene,r=r,
                            keep_sign=sum(np.sign(left)==np.sign(r)),q=q[gene],
                            rank_abs=ra.abs().rank(ascending=False)[gene],tested=len(ra)))
    df=pd.DataFrame(rows)
    print(df[((df.target.isin(['ART3','MSTN']))&(df.predictor.isin(['INSL3','SPINT3'])))|
             ((df.target=='EDA2R')&(df.predictor=='PRL'))].round(3).to_string(index=False))
    df.to_csv(Path(out)/'tracking.csv',index=False,float_format='%.8g')


def pregnancy(z,meta,out):
    trim=[z.loc[meta.index[meta.arm==f'pregnancy_trimester_{i}']]for i in (1,3)]
    a,b=trim
    assert len(a)==3 and len(b)==14
    base=z.columns.difference(panel()+TARGETS)
    rr=[]
    for center in [False,True]:
        x,y=[t.sub(t[base].median(axis=1),axis=0)if center else t for t in trim]
        t=contrast(y,x)
        focus=t.loc[['EDA2R','PRL','ART3','MSTN','INSL3','SPINT3']].copy()
        focus['abs_rank']=t['mean'].abs().rank(ascending=False)
        focus['centered']=center
        rr.append(focus[['mean','se','p','q','abs_rank','centered']])
    r=pd.concat(rr)
    print('pregnancy',r.loc[['PRL','EDA2R']].round(4))
    r.rename_axis('protein').reset_index().to_csv(Path(out)/'gestation.csv',index=False,float_format='%.7g')


if __name__=='__main__':
    path,trial,out=sys.argv[1:]
    a=readtrial(trial)[1]
    d,meta=read(path)
    x,pairs,z,v=full(d,meta,a)
    bg=challenges(meta,pairs,d,x,z,v,out)
    correlations(v,bg,out)
    pregnancy(z,meta,out)
