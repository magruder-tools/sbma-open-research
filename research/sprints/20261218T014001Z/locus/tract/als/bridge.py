"""L13e. Offsets of healthy controls across two distinct reference systems."""
from analyze import *
import duckdb
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from sources import ukb


def readmatrix(f):
    op=gzip.open if f.endswith('.gz')else open
    with op(f,'rb')as q:assert hashlib.file_digest(q,'md5').hexdigest()=='6753626d76411ab53fd7c7aa2c314390'
    db=duckdb.connect(config={'threads':1,'memory_limit':'850MB'})
    db.execute("""create table d as select SampleID_deidentified as key, ML_cohort as split,
        Diagnosis as diagnosis, Sex as sex, Age_Collection as age, Plasma_collection_tube_type as tube,
        Olink_Plate_No as plate, Olink_Plate_Position as well, "Index" as ix, OlinkID as oid,
        Assay as assay, Panel as panel, Assay_Warning as flag, NPX as value_npx, LOD as lim
        from read_csv_auto(?,delim='\t',nullstr=['NA',''],
          types={'Age_Collection':'DOUBLE','SampleID_deidentified':'VARCHAR','Sex':'VARCHAR',
                 'NPX':'DOUBLE','LOD':'DOUBLE'}) where ML_cohort is not null""",[f])
    y=db.execute('select distinct key,split,diagnosis,sex,age,tube,plate,well,ix from d order by key').fetchdf().set_index('key')
    a=db.execute('select distinct oid,assay,panel from d order by oid').fetchdf().set_index('oid')
    assert y.index.is_unique and len(y)==660 and a.index.is_unique and len(a)==2886
    assert not y.drop(columns='well').isna().any().any() and not y.duplicated(['plate','ix']).any()
    assert y.well.isna().sum()==1 and not y.dropna().duplicated(['plate','well']).any()
    y['case']=y.diagnosis.eq('ALS').astype(int)
    assert (y.groupby('plate').tube.nunique()==1).all()
    assert db.execute('select count(*) from (select key,oid from d group by all having count(*)>1)').fetchone()[0]==0
    assert db.execute('select count(*) from d').fetchone()[0]==len(y)*len(a)
    d=db.execute("select value_npx,lim,(flag='WARN')::int as warn from d order by key,oid").fetchdf()
    assert not d.isna().any().any()
    db.close()
    return (y,a)+tuple(pd.DataFrame(d[k].to_numpy().reshape(len(y),len(a)),index=y.index,columns=a.index)
                        for k in ['value_npx','lim','warn'])


def gap(y,z):
    """Adjusted heparin minus EDTA controlling for age and split (and sex if pooled)."""
    x=[np.ones(len(y)),y.tube=='HEPARIN',(y.age-60)/10,y.split=='Testing']
    if y.sex.nunique()==2:x.append(y.sex=='Male')
    x=np.column_stack(x)
    assert np.linalg.matrix_rank(x)==x.shape[1]
    v=z.loc[y.index].values
    b=np.linalg.pinv(x) @ v
    ss=np.sqrt(((v-x @ b)**2).sum(axis=0)/(len(y)-len(b)))
    return pd.Series(b[1],index=z.columns),pd.Series(ss,index=z.columns)


def audit(y,a,z,lod,warn,sun,out):
    m=y.split.isin(['Training','Testing'])
    healthy=y[m&y.diagnosis.eq('Healthy_control')]
    assert len(healthy)==214
    res=a.join(ukb(sun))
    res['warn']=warn.loc[y[m].index].sum(axis=0)
    for name,h in [('both',healthy),('m',healthy[healthy.sex=='Male']),('f',healthy[healthy.sex=='Female'])]:
        assert h.tube.value_counts().min()>=15
        res[name],res[name+'_sd']=gap(h,z)
        res[name+'_lim']=gap(h,lod)[0]
        res[name+'_adj']=gap(h,z-lod)[0]
        assert (res[name+'_adj']-(res[name]-res[name+'_lim'])).abs().max()<1e-9
        for t in ['EDTA','HEPARIN']:
            v=h.index[h.tube==t]
            res[name+'_'+t]=z.loc[v].mean()
            res[name+'_lim_'+t]=lod.loc[v].mean()
            res[name+'_above_'+t]=(z.loc[v]>lod.loc[v]).mean()
    res['sex_rank']=res.male.rank(ascending=False)
    for x in ['both','m','f']:
        res[x+'_std']=res[x]/res[x+'_sd']
        for k in [x,x+'_lim',x+'_adj',x+'_std']:res[k+'_abs_rank']=res[k].abs().rank(ascending=False)
    agg=[]
    for label,sub in [('all',res),('available',res.dropna(subset=['male'])),('top10',res[res.sex_rank<=10]),
          ('top30',res[res.sex_rank<=30]),('top100',res[res.sex_rank<=100]),('other',res[res.sex_rank>100]),
          ('near_zero',res[res.male.abs()<.02]),('women',res.nsmallest(30,'male')),
          ('no_warning',res[res.warn==0])]:
        for k in ['both','m','f']:
            v=sub[k]
            l=sub[k+'_lim']
            u=sub[k+'_adj']
            r=sub.male
            agg.append(dict(set=label,sex=k,n=len(sub),male_available=r.count(),median=v.median(),
                     abs_med=v.abs().median(),lim_abs_med=l.abs().median(),adj_abs_med=u.abs().median(),
                     reduced=(u.abs()<v.abs()).sum(),abs_gt1=(v.abs()>1).sum(),adj_abs_gt1=(u.abs()>1).sum(),
                     rho_male=v.corr(r,method='spearman'),rho_lim=v.corr(l,method='spearman'),
                     r_pearson=v.corr(l),rho_abs=v.abs().corr(r.abs(),method='spearman'),
                     std_abs_med=sub[k+'_std'].abs().median()))
    stats_out=pd.DataFrame(agg)
    print(stats_out[stats_out.sex=='both'].round(3).to_string(index=False))
    stats_out.to_csv(out/'reference.csv',float_format='%.7g',index=False)
    p=res.loc[res.assay.isin(KEYS)|(res.sex_rank<=10)].sort_values('male',ascending=False)
    print(p[['assay','male','warn','both','both_lim','m','m_lim','f','f_lim','both_abs_rank','both_adj_abs_rank']].round(3).to_string(index=False))
    p.drop(columns=['age','bmi','sex_logp']).to_csv(out/'offsets.csv',float_format='%.7g')
    # A check of the crude discrepancy, fractions exceeding the recorded threshold,
    # and case effects by sex. Do not interpret low-end values as concentrations.
    k=res.index[res.assay.isin(KEYS[:3]+['ACRV1','TEX101','ART3','MSTN','RGMA','EDA2R','KLK3'])]
    table=[]
    for sex in ['Male','Female','Both']:
        v=y[m&(y.sex.eq(sex)if sex!='Both'else True)]
        for tube in ['All','EDTA','HEPARIN']:
            h=v if tube=='All' else v[v.tube==tube]
            r=z.loc[h.index,k]
            c=h.index[h.case==1]
            b=h.index[h.case==0]
            ok=(r>lod.loc[h.index,k])
            spec='age_split_plate'+('_sex_interaction' if sex=='Both'else '')
            t=fit(h,r,spec)
            u=fit(h,ok.astype(float),spec)
            assert t is not None
            t=t.rename(columns={'beta':'effect'})
            t['assay']=a.assay
            if sex!='Both':
                t['c_above']=ok.loc[c].sum()
                t['b_above']=ok.loc[b].sum()
                t['raw']=r.loc[c].mean()-r.loc[b].mean()
                t['unstrat_auc']=stats.mannwhitneyu(r.loc[c],r.loc[b],axis=0).statistic/(len(c)*len(b))
            t['above_effect']=u.beta
            table.append(t.assign(sex=sex,tube=tube,ncase=len(c),ncontrol=len(b)))
    pd.concat(table).to_csv(out/'sex.csv',float_format='%.7g')


if __name__=='__main__':
    f,out,sun=sys.argv[1:4]
    audit(*readmatrix(f),sun,Path(out))
