"""X12d. Post hoc organ check for the nominal C57BL/6J diet group."""
from extension import *
def run(cache,work,out):
    assert out!=root and root not in out.parents
    os.chdir(work)
    info=setup(cache)
    m=mapping()
    w=augment(read('w_full.tsv'),info,m)
    supported=w[(w.f>=.9)&w.Whigh.eq(True)].index
    dt=read('dt_full.tsv')
    x=read('counts.tsv')
    diet=x[x.study.eq('260764')&x.group.eq('C57BL/6J')]
    z=augment(diet,info,m)
    positive=set(z[z.index.isin(supported)&(z.a>0)].index)
    rows=[];genes=[]
    for lab,g in list(dt.groupby('group'))+list(diet.groupby('run'))+[('both_diet',diet)]:
        v=augment(g,info,m)
        v=v[v.index.isin(supported)]
        pos=v[v.a>0]
        for tag,k in [('all',v),('liver_top',v[v.top.eq('Liver')]),('other_annotated',v[v.top.notna()&~v.top.eq('Liver')])]:
            rows.append(dict(group=lab,subset=tag,sites=len(k),votes=k.n.sum(),alt=k.a.sum(),genes_with_alt=k[k.a>0].gene.nunique(),
                positions_with_alt=(k.a>0).sum(),also_positive_in_diet=k[k.a>0].index.isin(positive).sum()))
        for name,t in pos.groupby('gene'):
            genes.append(dict(group=lab,gene=name,symbol=t.symbol.iloc[0],top=t.top.iloc[0],sites=len(t),alt=t.a.sum()))
    write(rows,out/'x12_diet.csv')
    write(genes,out/'x12_diet_positive.csv')
if __name__=='__main__':run(*(Path(p).resolve() for p in sys.argv[1:]))
