"""P60a and P63p. Test which splice junctions are observed in two mouse studies.
Each sample contributes sparse features. All outputs are group summaries.
"""
from reference import *
from scipy.io import mmread
from threadpoolctl import threadpool_limits

def prior(c,s):
    # Only the previously audited gene-level and metadata files are needed.
    for tab in ['data.csv','severity_inputs.csv']:
        v=pd.read_csv(BASE.parents[1]/'muscle'/tab,header=None)
        for _,r in v[v[1].str.contains(s,na=False)].iterrows():
            if r[1].startswith(('sra.gene_sums.','sra.sra.')):
                with (c/r[1]).open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==r[2]
    md=pd.read_table(c/('sra.sra.'+s+'.MD.gz')).set_index('external_id')
    x=pd.read_table(c/('sra.gene_sums.'+s+'.M023.gz'),index_col=0,skiprows=2)
    md=md.loc[x.columns]
    assert md.index.is_unique and md.rail_id.is_unique and md.library_layout.eq('paired').all()
    if s==SEP[0]:
        a=md.library_name.str.extract(r'^(DN|CTL)-(0|1|3|7|14|30|90)-([1-4])$')
        assert a.notna().all().all() and len(a)==56 and not a.duplicated().any()
        md['arm']=a[0]+'_'+a[1];md['pair']=a[2]
    else:
        md['arm']=md.sample_title.str.extract(r'^(WT_VEH_CON|WT_VEH_DEN|WT_NVS-HD1_DEN|iRKO_VEH_DEN)_')[0]
        assert md.arm.isna().sum()==0 and (md.arm=='WT_VEH_CON').sum()==8 and (md.arm=='WT_VEH_DEN').sum()==7
    return md,x.sum()


def groups(md):
    for k in sorted(md.arm.unique()):
        yield k,md.index[md.arm.eq(k)]
    yield 'all',md.index


def exonmap(d):
    # Retain the coding transcript of Uchl1 and a nested terminal part of exon 1.
    exon={}
    with gzip.open(d/'mouse.exon_sums.M023.gtf.gz','rt') as f:
        for line in f:
            if not line.startswith('chr5\t') or 'gene_name "Uchl1";' not in line:continue
            p=line.strip().split('\t')
            j=int(re.search(r'exon_number (\d+);',line)[1])
            if 'ENSMUST00000031131.10' in line:
                label='e'+str(j)
            elif 'ENSMUST00000177194.2' in line and j==1:label='last81'
            else:continue
            exon[label]=(int(p[3]),int(p[4]))
    assert len(exon)==10 and exon['last81']==(66676242,66676322)
    expected=[(exon['e'+str(i)][1]+1,exon['e'+str(i+1)][0]-1)for i in range(1,9)]
    return exon,expected


def coverage(d,md,gs,s,exon):
    want={f'chr5|{a}|{b}|+':k for k,(a,b) in exon.items()}
    y={}
    with gzip.open(d/f'sra.exon_sums.{s}.M023.gz','rt') as f:
        for line in f:
            if line.startswith('chromosome|'):order=line.strip().split('\t')[1:]
            if not line.startswith('chr5|666'):continue
            name,data=line.strip().split('\t',1)
            if name not in want:continue
            k=want[name]
            v=np.fromstring(data,dtype=np.int64,sep='\t')
            assert len(v)==len(md)
            if k in y:assert np.array_equal(y[k],v)
            y[k]=v
    assert len(y)==len(want) and list(md.index)==order
    # Counts for a partly overlapping first exon. Subtract only the included portion.
    y['leading151']=y['e1']-y['last81']
    assert y['leading151'].min()>=0
    widths={k:b-a+1 for k,(a,b) in exon.items()}
    widths['leading151']=151
    assert widths['e1']==232
    for tag,ix in [('e3to9',range(3,10)),('e4to8',range(4,9))]:
        widths[tag]=sum(widths['e'+str(i)]for i in ix)
        y[tag]=sum(y['e'+str(i)]for i in ix)
    table=pd.DataFrame(y,index=md.index)
    per=table.div(pd.Series(widths),axis=1).div(gs,axis=0)*1e9
    result=[]
    for arm,idx in groups(md):
        t=per.loc[idx]
        for k in t:
            r=t[k]/t.e4to8.replace(0,np.nan)
            result.append([s,arm,k,len(t),widths[k],(t[k]>0).sum(),t[k].mean(),t[k].median(),r.median(),r.count()])
    return result


def junction(d,md,s,expected):
    prefix=f'sra.junctions.{s}.ALL.'
    t=pd.read_table(d/(prefix+'RR.gz'),usecols=range(6),low_memory=False)
    keys=pd.read_table(d/(prefix+'ID.gz')).rail_id
    assert set(keys)==set(md.rail_id) and len(keys)==len(md)
    ix=md.rename_axis('external_id').reset_index().set_index('rail_id').loc[keys,'external_id']
    assert set(ix)==set(md.index)
    u=(t.chromosome=='chr5')&(t.start.between(66676000,66687500)|t.end.between(66676000,66687500))
    e=(t.chromosome=='chrX')&(t.start.between(100392385,100395850)|t.end.between(100395018,100396904))
    with threadpool_limits(limits=1),gzip.open(d/(prefix+'MM.gz'),'rb') as h:
        mat=mmread(h).tocsr()
    assert mat.shape==(len(t),len(keys))
    a=t.loc[u|e].copy()
    q=pd.DataFrame(mat[(u|e).values,:].toarray(),index=a.index,columns=ix)
    assert a.strand.eq('+').all()
    labels={v:'U'+str(k+1) for k,v in enumerate(expected)}
    labels.update({(100392385,100395018):'early',(100392385,100395027):'late',
                   (100395144,100395674):'internal',(100395144,100396904):'short',
                   (100395150,100396904):'long',(100395108,100396904):'shorter'})
    cats=[labels.get((r.start,r.end),'other')for r in a.itertuples()]
    rows=[];bounds=[];omissions=[]
    for arm,keep in groups(md):
        t0=q.loc[:,keep]
        m=t0.sum(axis=1)
        for i,cat in zip(a.index,cats):
            r=a.loc[i]
            rows.append([s,arm,cat,i+1,r.chromosome,r.start,r.end,int(r.annotated),len(keep),m[i],
                         int((t0.loc[i]>0).sum()),int(t0.loc[i].max())])
        sub=t0.groupby(cats).sum()
        def total(k):return int(sub.loc[k].sum()) if k in sub.index else 0
        numer=[total('early'),total('short')]
        denom=[sum(total(k)for k in ks)for ks in [('early','late'),('internal','short','long','shorter')]]
        shared=sum((sub.loc['early']>0)&(sub.loc['short']>0))
        for label,eligible in [('early',['early','late']),('short',['internal','short','long','shorter'])]:
            num=sub.loc[label]
            den=sub.reindex(eligible,fill_value=0).sum()
            frac=num/den.replace(0,np.nan)
            left=(num.sum()-num)/(den.sum()-den).replace(0,np.nan)
            omissions.append([s,arm,label,len(num),sum(num>0),sum(den>0),sum(num),sum(den),
                              frac.mean(),left.min(),left.max(),left.count()])
        for R in [1,2,4]:
            if min(denom)==0:lo=hi=np.nan
            else:
                a1,a2=[p/(p+R*(n-p)) for p,n in zip(numer,denom)]
                b1,b2=[R*p/(R*p+n-p) for p,n in zip(numer,denom)]
                lo,hi=max(0,a1+a2-1),min(b1,b2)
            bounds.append([s,arm,R,len(keep),*numer,*denom,shared,lo,hi])
    return rows,bounds,omissions


if __name__=='__main__':
    d,c,out=map(Path,sys.argv[1:4])
    out.mkdir(exist_ok=True,parents=True)
    sources(d,False)
    exon,expected=exonmap(d)
    cov=[];joins=[];poss=[];omit=[]
    for s in SEP:
        md,gs=prior(c,s)
        cov.extend(coverage(d,md,gs,s,exon))
        rows,b,drop=junction(d,md,s,expected)
        joins.extend(rows);poss.extend(b);omit.extend(drop)
    for name,z,fields in [
        ('Uchl1',cov,'region n bases detected mean median medianVs4to8 defined'),
        ('junctions',joins,'label row chromosome start end annotated n total positive largest'),
        ('omission',omit,'site n positive defined numerator denominator meanShare omitMin omitMax omitDefined'),
        ('Eda',poss,'bias n earlierIncoming shortDirect allIncoming allOutgoing bothInLibrary low high')]:
        a=pd.DataFrame(z,columns=('study arm '+fields).split())
        print(name,len(a))
        a.to_csv(out/(name+'.csv'),index=False,float_format='%.10g')
