"""P62d,f. Audit source coverage and challenge estimates using raw protein.
The alternative gene-key checks never match samples by expression.
"""
from states import *
REPO={
  "counts_ft.csv": [
    "https://raw.githubusercontent.com/rmj822/human_skeletal_muscle_fiber_heterogeneity_beyond_myosin_heavy_chains/27775ef6584276ac6ef5508c19a1015ba5063602/data-raw/counts_ft.csv",
    "ecf8aa538d497925a6ce7bde1e7c2844fdba4a9c5a229425106becab72a39064"
  ],
  "filtered_counts_transcriptomics.csv": [
    "https://raw.githubusercontent.com/rmj822/human_skeletal_muscle_fiber_heterogeneity_beyond_myosin_heavy_chains/27775ef6584276ac6ef5508c19a1015ba5063602/data-raw/filtered_counts_transcriptomics.csv",
    "ae3508a487cb1d7403f7f2cfbac4720cd13a1265b16767f2d3c7cc0dfc4f26af"
  ],
  "raw_proteomics.csv": [
    "https://raw.githubusercontent.com/rmj822/human_skeletal_muscle_fiber_heterogeneity_beyond_myosin_heavy_chains/27775ef6584276ac6ef5508c19a1015ba5063602/data-raw/raw_proteomics.csv",
    "9962ce40bed42151e801968bf7993fa80ce91dc26f59aef62d9226b1dd919e57"
  ],
  "metadata_proteomics.csv": [
    "https://raw.githubusercontent.com/rmj822/human_skeletal_muscle_fiber_heterogeneity_beyond_myosin_heavy_chains/27775ef6584276ac6ef5508c19a1015ba5063602/data-raw/metadata_proteomics.csv",
    "3cac3f227189b633f790196ee3715b1509df6fc2cb322dcac871e6a98e295bd1"
  ]
}



def verify_rna(d,out,x,a):
    f=matrix(d,1)
    assert f.shape==(28870,999) and f.isna().all(axis=1).sum()==46
    cols=x.columns.intersection(f.columns)
    shared=x.index[~x.index.str.startswith('numeric_key')].intersection(f.index)
    assert len(shared)==7384 and len(cols)==886
    assert np.array_equal(f.loc[shared,cols],x.loc[shared,cols])
    assert a[~a.index.isin(cols)].subject.nunique()==1
    assert len(set(shared).intersection(['SLN','ATP2A1','ATP2A2','MYH7','MYH2','MYH1']))==6
    c=pd.read_csv(d/'filtered_counts_transcriptomics.csv',index_col=0)
    h=pd.read_csv(d/'counts_ft.csv').set_index('Sample')
    assert x.shape==c.shape and set(x)==set(c)==set(h.index)
    assert x.index.is_unique and c.index.is_unique and h.index.is_unique
    key=x.index.intersection(c.index)
    assert len(key)==7407 and (x.loc[key].values==c.loc[key,x.columns].values).all()
    # The alternative unfiltered source has fewer columns. Do not fill
    # this by matching on outcomes. Repeat excluding the affected donor.
    valid=[t for t,u in a.groupby('subject') if set(u.index)<=set(cols)]
    assert len(valid)==13
    z=x.loc[:,a.subject.isin(valid)]
    gt=SUBSETS['MYH']
    pure=h.fiber_type_MYH.map({'Type 1':'MYH7','Type 2A':'MYH2','Type 2X':'MYH1'})
    keep=pure.dropna()
    assert len(keep)==729 and (x.loc[gt,keep.index].idxmax()==keep).all()
    parts=[]
    for which,lab in [('retyped',labels(x,gt,.8)),('repository',pure),('complete_key',labels(z,gt,.8))]:
        m=a.assign(lab=lab)
        for g,b in [('MYH2','MYH7'),('MYH1','MYH2')]:
            v,n=aggregate(x,m,None,g,b,['subject'],'RNA_pool',1)
            parts.extend([[which,g,b,*n,*row]for row in stats(v)])
    keys='classes arm ref nRef nArm nComparisons gene '+FIELDS
    pd.DataFrame(parts,columns=keys.split()).to_csv(out/'retype.csv',index=False,float_format='%.10g')
    print('RNA raw, processed and repository checks passed',flush=True)


def verify_protein(d,out,p,b):
    src=matrix(d,2)
    code=pd.read_csv(d/'raw_proteomics.csv',index_col=0)
    meta=pd.read_csv(d/'metadata_proteomics.csv').set_index('fiberID')
    assert src.shape==code.shape==(3009,1038)
    assert set(meta.index)==set(b.index)
    assert (b.subject==meta.loc[b.index,'subject']).all()
    cols=src.columns.intersection(p.columns)
    assert len(cols)==969
    trimmed=src.columns.str.replace(r'\.\.\.\d+$','',regex=True)
    diff=p.columns.difference(cols)
    assert set(diff)==set(trimmed[trimmed.duplicated(False)]).intersection(p.columns)
    assert not src.index.to_series().str.contains(r'\bSLN\b|sarcolipin',case=False,na=False).any()
    gene=code.index[code.index.notna()&~code.index.duplicated(False)]
    common=gene.intersection(src.index[~src.index.duplicated(False)])
    assert len(common)==2976
    assert np.allclose(code.loc[common,src.columns],src.loc[common],rtol=1e-7,equal_nan=True)
    m=code.loc[gene,cols]
    counts=m.notna().sum(axis=1)
    retained=counts.index.intersection(p.index)
    assert len(retained)==1683
    q=counts.loc[retained]
    # Five unresolved columns can change the denominator,
    # so bound the number meeting each cutoff across missing columns.
    dtab=[]
    for cut in [.30,.50,.60,.69,.70,.71,.80]:
        dtab.append([cut,(counts>=cut*969).sum(),(q>=cut*969).sum(),
                    (counts>=cut*974).sum(),(counts+5>=cut*974).sum()])
    pd.DataFrame(dtab,columns=['cut','raw_overlap_pass','filtered_overlap_pass',
                 'min_full_pass','max_full_pass']).to_csv(out/'coverage.csv',index=False)
    print('Protein checks',len(gene),len(common),q.min(),len(cols))
    return m,b.loc[cols]


def test_protein(m,b,out):
    # Keep only exactly matched samples, using raw available intensities.
    # Raw median normalization uses the same scalar for each marker in a
    # fiber. Log ratios do not depend on it. No replacement of missing LFQ.
    fast=m.loc['MYH1']+m.loc['MYH2']
    x=m.loc['MYH1']/fast
    v=fast/(fast+m.loc['MYH7'])
    med=m.loc[m.notna().mean(axis=1)>=.7].median()
    assert med.min()>0
    norm=np.log2(m/med)
    rows=[]
    for cut in [.60,.80,.90]:
        for marker in ['ATP2A1','ATP2A2','PLN','CANX','RYR1','CASQ1','CASQ2']:
            if marker not in m.index:continue
            raw=np.log2(m.loc[marker])
            for method,y in [('median',norm.loc[marker]),('raw',raw),('detected',raw.notna().astype(int)),
                              ('ratio_CANX',raw-np.log2(m.loc['CANX'])),('ratio_pump',raw-np.log2(m.loc['ATP2A1']))]:
                if (method,marker) in [('ratio_CANX','CANX'),('ratio_pump','ATP2A1')]:continue
                dat=pd.DataFrame(dict(x=x,y=y,fast=v))
                n=0;val=[];adj=[];valid=0
                for _,ix in b.groupby('subject').groups.items():
                    q=dat.loc[ix].dropna()
                    q=q[q.fast>=cut]
                    if len(q)<6 or q.x.nunique()<3:continue
                    n+=len(q)
                    if method=='detected':valid+=q.y.sum()
                    if q.y.nunique()<2:continue
                    val.append(spearmanr(q.x,q.y).statistic)
                    # Rank residuals after indicator adjustment for MS batch.
                    cov=pd.get_dummies(b.loc[q.index,'MS_batch']).astype(float).values
                    both=q[['x','y']].rank().values
                    resid=both-cov @ np.linalg.lstsq(cov,both,rcond=None)[0]
                    adj.append(np.corrcoef(resid.T)[0,1])
                for label,u in [('simple',val),('batch',adj)]:
                    rows.append([cut,marker,method,label,n,valid if method=='detected'else np.nan,*desc(np.array(u))])
    col='cut marker measure adjust fibers detected '+FIELDS
    pd.DataFrame(rows,columns=col.split()).to_csv(out/'raw_gradient.csv',index=False,float_format='%.10g')


if __name__=='__main__':
    d,out=map(Path,sys.argv[1:3]);out.mkdir(exist_ok=True,parents=True)
    check(d,{**FILES,**REPO},'--fetch' in sys.argv)
    (r,a),(p,b)=pairs(d)
    t,m=verify_protein(d,out,p,b)
    test_protein(t,m,out)
    verify_rna(d,out,r,a)
