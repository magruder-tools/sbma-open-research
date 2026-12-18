"""P59e,f,i,j. Validate summaries, compare choices of reference and
cross-check the joint probability calculation by direct grouping.
"""
from overlap import *


def ratios(out):
    x=pd.read_csv(out/'standard_mouse.csv')
    t=x.loc[(x.scale==2)&x.gate.eq('omitMTJ')]
    a=t.pivot(index='gene',columns='i',values='cpm')
    s=a.loc['Eda2r Map3k14 Nfkb2 Relb Eda Uchl1 Sln Runx1'.split()]
    assert (s>0).all().all()
    table={}
    for g,u in [('CPM',s)]+[(g,s.div(a.loc[g],axis=1)) for g in REF]:
        table[g]=np.log2(u.iloc[:,3:].mean(axis=1)/u.iloc[:,:3].mean(axis=1))
    r=pd.DataFrame(table)
    r.to_csv(out/'references.csv',float_format='%.9g')
    print(r.round(3).to_string())


def audit(folder,cache,out):
    z,lists,d,act=read(folder,cache,out)
    a,b,c=scores(z,lists)
    main=a.idxmax(axis=1)
    s=z[eligible(z)&main.isin(clusters.myo)].copy()
    s['group']=main.loc[s.index]
    x=pd.read_csv(out/'co_mouse.csv')
    cols=['observed','expected','variance']
    for A,B in PAIRS:
        dep=s.umi-s[A]-s[B]
        genes=s.genes-s[A].gt(0).astype(int)-s[B].gt(0).astype(int)
        v=s.assign(a=s[A].gt(0),b=s[B].gt(0),co=s[A].gt(0)&s[B].gt(0),
                   u=np.floor(2*np.log2(dep)),genesbin=np.floor(2*np.log2(genes)),
                   r=pd.cut(s.mito/dep,[-1,.01,.03,1]))
        part=v.groupby(['i','group','u','genesbin','r'],observed=True)
        t=part[['a','b','co']].sum()
        t['n']=part.size()
        t['observed']=t.co
        t['expected']=t.a*t.b/t.n
        t['variance']=((t.a*(t.n-t.a)*t.b*(t.n-t.b))/(t.n**2*(t.n-1))).fillna(0)
        calc=t[cols].groupby(level='i').sum()
        prev=x.loc[x.a.eq(A)&x.b.eq(B)&x.gate.eq('classes')].sort_values('mouse')
        assert np.allclose(calc,prev[cols],rtol=1e-7,atol=1e-8)
    print('Direct comparisons agree in',len(PAIRS)*6,'mouse by pair checks')
    d=pd.read_csv(out/'directions_checked.csv')
    assert len(d)==480
    assert d.pool_match.sum()==480 and d.equal_match.sum()==72
    p=d.loc[(d.low==300)&(d.mt==.1)&~d.pool_inside]
    assert p.gene.to_list()==['Pax2']
    ratios(out)


if __name__=='__main__':
    with threadpool_limits(limits=1):audit(*map(Path,sys.argv[1:]))
