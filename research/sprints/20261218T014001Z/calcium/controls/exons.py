"""P63m. Orthogonal interval calculation for the Uchl1 region in both strains."""
from tracks import *
from denominators import stats


def boundaries(d):
    ucsc=pd.read_table(d/'mm9.gz',header=None).set_index(1)
    def intervals(tx):
        z=ucsc.loc[tx]
        assert z[2]=='chr5'
        positions=lambda i:list(map(int,z[i].rstrip(',').split(',')))
        return np.array(list(zip(positions(9),positions(10))))
    a,b=intervals('NM_011670'),intervals('NR_102714')
    assert len(a)==9 and len(b)==5
    overlaps=lambda s,t,u,v:max(0,min(t,v)-max(s,u))
    assert [any(overlaps(s,t,u,v)>0 for u,v in b) for s,t in a]==[True,True]+[False]*7
    regions={'sense':a,'antisense':b,'sense_separate':a[2:],'antisense_separate':b[:-1],
             'first_two':a[:2],'introns_3to9':np.column_stack((a[2:-1,1],a[3:,0])),
             'flank_after':np.array([[a[-1,1],a[-1,1]+1000]])}
    for i,ar in enumerate(a):regions['exon'+str(i+1)]=ar[None,:]
    return regions


def local(blob,tag,regions):
    # Use direct local intersections independent of the cumulative integrator.
    with gzip.GzipFile(fileobj=io.BytesIO(blob)) as f:
        assert tag in f.readline().decode()
        v=pd.read_table(f,names=['chrom','a','b','h'],dtype={'chrom':'category','a':'int32','b':'int32','h':'float64'})
    v=v.loc[(v.chrom=='chr5')&(v.a<67080000)&(v.b>67017000)]
    a,b,h=v.a.to_numpy(),v.b.to_numpy(),v.h.to_numpy()
    result={}
    for label,pairs in regions.items():
        amount=sum(np.sum(h*np.maximum(0,np.minimum(b,t)-np.maximum(a,s))) for s,t in pairs)
        result[label]=amount/(pairs[:,1]-pairs[:,0]).sum()
    return result


def ranks(y,name):
    r=y.iloc[:,[3,4,5,9,10,11]]
    left=y.iloc[:,[0,1,2,6,7,8]]
    z=np.arange(6)<3
    def diff(x):return x.loc[:,z].mean(axis=1)-x.loc[:,~z].mean(axis=1)
    for threshold in [0,.1,1,5,10]:
        for pc in [0,.01,.05,.5,1.]:
            a=r.loc[r.min(axis=1)>threshold]
            u=diff(np.log2(a+pc))
            both=u-diff(np.log2(left.loc[u.index]+pc)) if pc else None
            for v,t in [(u,'right'),(both,'right_minus_left')]:
                if v is None or 'Uchl1' not in v.index:continue
                yield [name,threshold,pc,t,len(v),v['Uchl1'],1+(v>v['Uchl1']).sum()]


def run(d,out,fetch):
    init(d,fetch)
    x,urls=data(d)
    regs=boundaries(d)
    agg=[]
    for i,(tag,url) in enumerate(urls.items()):
        f=d/('track'+str(i)+'.gz')
        if f.exists():blob=f.read_bytes()
        elif fetch:blob=get(url)
        else:raise FileNotFoundError(f)
        assert hashlib.sha256(blob).hexdigest()==HASH[i]
        a=local(blob,tag,regs)
        prior=pd.read_csv(out/('tr'+str(i)+'.csv'),index_col=0)['mm9']
        for k,g in [('sense','Uchl1'),('antisense','Uchl1os')]:
            assert abs(a[k]-prior[g])<1e-5
        print('validated',i,flush=True)
        agg.append(a)
    y=pd.DataFrame(agg).T
    rows=[]
    for g,r in y.iterrows():
        for what,use in [('left',[0,1,2,6,7,8]),('right',[3,4,5,9,10,11])]:
            a=r.to_numpy()[use]
            z=np.arange(6)<3
            for pc in [.01,.5,1.]:
                rows.append([g,what,pc,*stats(np.log2(a+pc),z,False)])
    df=pd.DataFrame(rows,columns='region side offset BALB C57 delta min max positive total omitMin omitMax'.split())
    df.to_csv(out/'exons.csv',index=False,float_format='%.10g')
    tr=pd.concat([pd.read_csv(out/('tr'+str(i)+'.csv'),index_col=0)['mm9'] for i in range(12)],axis=1)
    tr[tr<1e-9]=0
    v=list(ranks(x.iloc[:,8:],'released'))+list(ranks(tr,'track'))
    pd.DataFrame(v,columns='type aboveEachRight offset contrast genes C57minusBALB rank'.split()).to_csv(out/'ranks.csv',index=False)


if __name__=='__main__':
    run(Path(sys.argv[1]),Path(sys.argv[2]),'--fetch' in sys.argv)
