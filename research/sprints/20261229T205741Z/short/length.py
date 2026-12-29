"""Test an apparent count floor at three prespecified intron lengths.
Count nonzero sample-by-splice-junction cells. These are not independent trials.
"""
from identity import *
import csv,collections
from tissues import LOCI
cuts=[50000,100000,200000]
def collect(f):
    d={}
    csv.field_size_limit(16_000_000)
    for r in csv.DictReader(open(f),delimiter='\t'):
        k=r['chromosome'],int(r['start']),int(r['end']),r['strand']
        n=k[2]-k[1]+1
        assert n==int(r['length']) and k not in d
        c=collections.Counter(int(p.split(':')[1]) for p in r['samples'].split(',') if p)
        assert c.total()==int(r['samples_count']) and sum(k*v for k,v in c.items())==int(r['coverage_sum'])
        d[k]=c
    return d
def run(folder,out):
    f=data(folder,{'ann','edges'})
    summary=[];examples=[];paired=[];dist=[]
    for s in range(4):
        name=['AR_interval','chr1','chr12','chrX'][s]
        z=[collect(f[p]) for p in (['snap.txt','snapR3.txt'] if s==0 else [f'other{s}_{i}.txt' for i in [1,2]])]
        for shared in [False,True]:
            universe=(set(z[0])&set(z[1])) if shared else set.union(*map(set,z))
            for i,d in enumerate(z,1):
                u=sorted(universe&set(d))
                def size(k):return k[2]-k[1]+1
                for lo,hi in zip([0]+cuts,cuts+[10**9]):
                    v=[k for k in u if lo<size(k)<=hi]
                    obs=[sum(d[k][c] for k in v) for c in [1,2,3]]
                    n=sum(d[k].total() for k in v)
                    expected=lambda k:1+sum(size(k)>t for t in cuts)
                    fail=[sum(d[k][r] for r in range(1,expected(k))) for k in v]
                    summary.append(dict(region=name,restricted_to_both=shared,compilation=i,above=lo,up_to=hi,
                               junctions=len(v),nonzero=n,one=obs[0],two=obs[1],three=obs[2],four_plus=n-sum(obs),
                               below_rule=sum(fail),junctions_below_rule=sum(q>0 for q in fail)))
                for a in [1,2,3,4]:
                    v=[size(k) for k in u if d[k][a]]
                    dist.append(dict(region=name,restricted_to_both=shared,compilation=i,reads=a,
                             junctions_with_this_count=len(v),longest=max(v) if v else None))
                if s==0 and not shared:
                    for label,(l,r) in LOCI.items():
                        k=('chrX',l,r,'+')
                        if k not in d:continue
                        x=d[k]
                        examples.append(dict(compilation=i,junction=label,span=size(k),recorded_samples=x.total(),
                                        one=x[1],two=x[2],three=x[3],four_plus=x.total()-x[1]-x[2]-x[3]))
    write(out,'count_floors',summary);write(out,'longest',dist);write(out,'AR_counts',examples)
    x=pd.DataFrame(summary).query('region!="AR_interval"')
    cols=['junctions','nonzero','one','two','three','four_plus','below_rule','junctions_below_rule']
    write(out,'floor_totals',x.groupby(['restricted_to_both','compilation','above','up_to'])[cols].sum().reset_index())
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable checks')
    run(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else HERE/'results')
