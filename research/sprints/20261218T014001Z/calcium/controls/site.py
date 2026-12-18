"""P65e. Pln signal across the coding span and the downstream concentration of short models."""
from windows import *
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'splice'))
from mouse import region,reverse
from itertools import product

# Endpoints copied from in-silico matching, using the Methods on p. 7, first two oligos.
PAPER='df6e7c31499bc5c82cba48b07f9cff607ba0583a6283bbabea16e86698fe0600'
SITES=[(53343969,53343989),(53344194,53344216)]
INTERVALS={'CDS':(53343864,53344022),'overlap_zone':(53344128,53344271),
           'short_85':(53344183,53344267),'rest_UTR':(53344272,53345999),
           'afterStop':(53344023,53344127),'forward':SITES[0],'reverse':SITES[1],
           'assay':(SITES[0][0],SITES[1][1]),'lastExon':(53343757,53345999)}


def paper(f,s):
    import pymupdf as fitz
    assert hashlib.sha256(f.read_bytes()).hexdigest()==PAPER
    t=fitz.open(f)[6].get_text().split('The primers used')[1]
    p,q=re.findall('[ATCG]{12,}',t)[:2]
    for oligo,(a,b) in zip([p,reverse(q)],SITES):
        assert s.count(oligo)==1 and s[a-53337631:b-53337630]==oligo


def run(d,cache,track,out,fetch):
    init(d,False)
    s=region(d,'p65pln',fetch)
    assert s==region(d,'p65pln9',fetch)
    if '--paper' in sys.argv:paper(Path(sys.argv[sys.argv.index('--paper')+1]),s)
    ref=loadref(d)
    lo=ref['Pln'][1][0][0]
    assert ref['Pln'][2]+280194+1==53343864 and ref['Pln'][3]+280194==53344022
    base=np.array([np.load(cache/f'local{i}.npz')['Pln'] for i in range(12)])
    w=pd.concat([pd.read_csv(track/f'tr{i}.csv',index_col=0).mm9 for i in range(12)],axis=1)
    # mm9 is indicated by all twelve checks of the original coordinates.
    ar=np.concatenate([base[:,a-lo:b-lo] for a,b in ref['Pln'][1]],axis=1)
    refval=ar.mean(axis=1)
    # NM_023129 two-exon model vs the row used in the earlier comparison.
    x,_=data(d)
    print('table transcript',x.at['Pln','tx'])
    if x.at['Pln','tx']=='NM_023129':
        assert np.allclose(refval,w.loc['Pln'].values,atol=1e-6)
    else:
        assert x.at['Pln','tx']=='NM_001141927'
        plus=np.concatenate([ar,base[:,53061787-lo:53061914-lo]],axis=1)
        assert np.allclose(plus.mean(axis=1),w.loc['Pln'].values,atol=1e-6)
    vals={'NM_023129':refval,'original':w.loc['Pln'].values}
    for k,(a,b) in INTERVALS.items():
        v=base[:,a-1-280194-lo:b-280194-lo]
        assert v.shape[1]==b-a+1
        vals[k]=v.mean(axis=1)
    means=[];diffs=[]
    for key,val in vals.items():
        for j,r in enumerate(val.reshape(4,3)):
            means.append([key,['CL','CR','BL','BR'][j],r.mean(),np.median(r),min(r),max(r),sum(r>0)])
        for pc in [0,.01,.1,.5]:
            for name in ['none','Gapdh','Hprt','Ppia','Atp2a2','Atp2a1','Sln']:
                if name!="none" and name not in w.index:continue
                denom=w.loc[name].values if name!='none' else np.ones_like(val)
                for q,side in [(0,'C'),(6,'B')]:
                    t=val[q:q+6]+pc
                    b=denom[q:q+6]+pc
                    if min(t)<=0 or min(b)<=0:continue
                    z=np.log2(t/b)
                    y,x=z[:3],z[3:]
                    delta=x.mean()-y.mean()
                    checks=np.r_[(x.sum()-x)/2-y.mean(),x.mean()-(y.sum()-y)/2]
                    diffs.append([key,side,pc,name,delta,int(np.sum(x[:,None]>y)),min(checks),max(checks)])
    out.mkdir(exist_ok=True,parents=True)
    for name,z,names in [('window',means,'window group mean median min max detected'),
                         ('effect',diffs,'window group offset denominator delta positive omitMin omitMax')]:
        pd.DataFrame(z,columns=names.split()).to_csv(out/f'{name}.csv',index=False,float_format='%.9g')


if __name__=='__main__':run(*map(Path,sys.argv[1:5]),'--fetch' in sys.argv)
