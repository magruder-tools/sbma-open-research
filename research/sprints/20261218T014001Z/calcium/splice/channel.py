"""P65h. Mouse Clcn1 sites in the two time courses and the denervation intervention study."""
from injury import *
from mouse import piece,reverse
from atlas import series,AGE
from patterns import junctions
from collections import Counter


def coordinates(d):
    x=piece(d,'p65clcn')
    a=x(42292941,42293018)
    y=x(42293444,42293522)
    b=x(42294078,42294156)
    c=x(42298799,42298924)
    assert len(y)==79 and x(42293523,42293524)=='GC'
    assert x(42294075,42294077)=='TAG' and b[:3]=='CAG'
    # Sites from the semi-quantitative Clcn1 assay in PMID 19692580.
    # Given the mapped flanks, no need to ship the oligonucleotides.
    for t in [a+b+c,a+y+b+c]:
        assert len(t[36:-61]) in [186,265]
    return (a,y,b,c)


def check_paper(d,path):
    import pymupdf,hashlib,re
    assert hashlib.sha256(path.read_bytes()).hexdigest()=='83d4c92232c302e1477fa377b89c9e66d130a39507243642a67533ce4f90382d'
    t=''.join(p.get_text() for p in pymupdf.open(path))
    t=re.sub('[^A-Za-z]','',t)
    a,y,b,c=coordinates(d)
    l=a[36:57];r=reverse(c[45:65])
    assert l in t and r in t
    for q,expected in [(a+b+c,186),(a+y+b+c,265)]:
        assert q.count(l)==q.count(reverse(r))==1
        assert q.index(reverse(r))+len(r)-q.index(l)==expected


def short(d,c,s):
    md,gs=prior(c,s)
    pre='sra.junctions.'+s+'.ALL.'
    rr=pd.read_csv(d/(pre+'RR.gz'),sep='\t',usecols=range(8),low_memory=False)
    ids=pd.read_table(d/(pre+'ID.gz')).rail_id
    assert ids.is_unique and set(ids)==set(md.rail_id)
    index=pd.Series(md.index,index=md.rail_id).loc[ids].values
    with threadpool_limits(limits=1),gzip.open(d/(pre+'MM.gz'),'rb') as f:
        v=mmread(f).tocsr()
    assert v.shape==(len(rr),len(ids))
    keys={'in7a':(42293019,42293443),'out7a':(42293523,42294077),
          'usual':(42293019,42294077),'plus3':(42293019,42294074),'minus3':(42293019,42294080),
          'upstream':(42291759,42292940),'downstream':(42294157,42298798)}
    terms={};rows=[]
    for tag,(a,b) in keys.items():
        hit=rr.index[(rr.chromosome=='chr6')&(rr.strand=='+')&(rr.start==a)&(rr.end==b)]
        assert len(hit)<=1
        if len(hit):terms[tag]=v[hit[0]].toarray().ravel()
        rows.append([s,tag,a,b,hit[0]+1 if len(hit) else None,terms[tag].sum() if len(hit) else None])
    assert 'out7a' not in terms
    r=pd.DataFrame(terms,index=index).loc[md.index]
    r['acceptors']=r.usual+r.plus3+r.get('minus3',0)
    # Proxy measures for the branch at one donor. The downstream edge is absent.
    z=[];w=[]
    for den in ['usual','acceptors','upstream','downstream']:
        m=r[den]+(r.in7a if den in ['usual','acceptors'] else 0)
        frac=100*r.in7a/m.replace(0,np.nan)
        for g,ix in groups(md):
            if g=='all':continue
            f=frac.loc[ix]
            z.append([s,den,g,len(f),f.count(),r.in7a.loc[ix].sum(),m.loc[ix].sum(),r.plus3.loc[ix].sum(),
                      f.mean(),f.min(),f.max(),100*r.in7a.loc[ix].sum()/m.loc[ix].sum()])
        pairs=([(f'DN_{k}',f'CTL_{k}') for k in (0,1,3,7,14,30,90)] if s==SEP[0] else
               [('WT_VEH_DEN','WT_VEH_CON'),('WT_NVS-HD1_DEN','WT_VEH_DEN'),('iRKO_VEH_DEN','WT_VEH_DEN')])
        for a,b in pairs:
            def sub(t):
                ix=md.loc[md.arm==t]
                if 'pair' in md:
                    ix=ix.sort_values('pair')
                    assert list(ix.pair)==['1','2','3','4']
                return frac.loc[ix.index].to_numpy()
            u,y=sub(a),sub(b)
            if not np.isfinite(np.r_[u,y]).all():continue
            l=(u.sum()-u)/(len(u)-1)
            h=(y.sum()-y)/(len(y)-1)
            if 'pair' in md:o=l-h;e=u-y
            else:o=np.r_[l-y.mean(),u.mean()-h];e=(u[:,None]-y).ravel()
            w.append([s,den,a,b,u.mean()-y.mean(),int((e>0).sum()),len(e),o.min(),o.max()])
    return rows,z,w


def long(d):
    table=[]
    for r,x in series(d):
        z=Counter()
        for g,t,n,k,sub,nt,bp,chrom,strand,ex in x['rows']:
            if g!='Clcn1':continue
            assert (chrom,strand)==('chr6','+')
            edges=junctions(ex)
            a=(42293018,42293444) in edges
            b=(42293522,42294078) in edges
            h=any((42293522,v) in edges for v in (42294075,42294078,42294081))
            u=(42293018,42294078) in edges
            v=(42293018,42294075) in edges
            w=(42293018,42294081) in edges
            for name,value in [('total',1),('entry',a),('both',a and b),('bothAll',a and h),
                               ('usual',u),('plus3',v),('minus3',w)]:
                if value:z[name]+=n
        table.append(dict(age=r['age'],**z))
    m=pd.DataFrame(table).fillna(0).groupby('age').sum().loc[AGE].astype(int)
    m['entryShare']=100*m.entry/(m.entry+m.usual+m.get('plus3',0)+m.get('minus3',0))
    return m


if __name__=='__main__':
    d,c,out=map(Path,sys.argv[1:4]);out.mkdir(exist_ok=True,parents=True)
    sources(d,False);coordinates(d)
    if '--paper' in sys.argv:check_paper(d,Path(sys.argv[sys.argv.index('--paper')+1]))
    parts=[short(d,c,s) for s in SEP]
    for i,(fn,fields) in enumerate([
        ('edges','study site start end row total'),
        ('levels','study denominator group n available incoming base plus3 mean min max pooled'),
        ('differences','study denominator arm reference effect positive comparisons low high')]):
        pd.DataFrame(sum([t[i] for t in parts],[]),columns=fields.split()).to_csv(out/('channel_'+fn+'.csv'),index=False)
    long(d).to_csv(out/'channel_age.csv')
