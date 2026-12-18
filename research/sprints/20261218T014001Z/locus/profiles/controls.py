"""Compare the 39-vector with public Oxford profiles at nonlocal markers."""
import sys,numpy as np
from scipy.stats import rankdata
from compare import setup
from sumdata import Oxford

def ranks(x):
    r=rankdata(x,axis=1)
    r-=r.mean(axis=1,keepdims=True)
    return r/np.sqrt(np.sum(r**2,axis=1,keepdims=True))


def run(sbma,sun,cache):
    base=setup(sbma,sun)
    d=base[base.ncr.notna()].sort_values('name')
    h=d[d.name!='EDA2R']
    assert len(h)==39
    a=Oxford('p',cache)
    labels=['ndelta','udelta','nt','ut','ncr','ucr','ucp']
    test=ranks(h[labels].to_numpy().T)
    for rs,(i,info) in a.markers().items():
        j,ix=divmod(i,1048576)
        chrom=a.chr[j*1048576:(j+1)*1048576].astype(int)+1
        col=lambda name:np.concatenate([a.col(name,v) for v in range(16*j,16*j+16)])
        pos=col('pos').astype(float)
        f=col('eaf').astype(float)
        minor=np.minimum(f,1-f)
        gap=np.abs(minor-minor[ix])
        g=chrom[ix]
        other=(chrom!=g)&(minor>0)
        near=(chrom==g)&(np.abs(pos-pos[ix])<=5e5)
        use=np.r_[np.flatnonzero(near),np.argsort(np.where(other,gap,np.inf),kind='stable')[:12000]]
        assert len(np.unique(use))==len(use)
        m=np.where(use==ix)[0].item()
        pred=[]
        for tag in ['eda2r']+list(h.name.str.lower()):
            v=a.zscore(tag,j)[use].astype(float)
            scales=a.m['traits/qd_ukb_'+tag+'/.zattrs']['se_scale']
            # All traits for a single variant share the positive SE unit. It cancels from ranks.
            pred.append(v*np.array([scales[str(ch)] for ch in chrom[use]]))
        arr=np.array(pred).T
        finite=(np.isfinite(arr)&(arr!=0)).all(axis=1)
        assert finite[m]
        z=arr[:,1:]*np.sign(arr[:,0,None])
        ok=np.flatnonzero(other[use]&finite)[:10000]
        assert len(ok)==10000
        block=chrom[use]*1000+pos[use]//1000000
        grid=ok[np.unique(block[ok],return_index=True)[1]]
        adj=np.flatnonzero(near[use]&finite&(use!=ix))
        r=ranks(z) @ test.T
        print('marker',rs,'valid controls',len(ok),'max minor freq distance',gap[use[ok]].max(),'bins',len(grid),'neighbors',len(adj))
        same=((z*h.ndelta.to_numpy()>0)&(z*h.udelta.to_numpy()>0)).sum(axis=1)
        up=(z>0).sum(axis=1)
        print('observed_up',up[m],'disease_up',(h.ndelta>0).sum())
        scores=dict(up=up,both=same,**dict(zip(labels,r.T)))
        for c,stat,diff in [('ncr','nt','ndelta'),('ucr','ut','udelta'),('ucp','ut','udelta')]:
            scores[c+'-'+stat]=scores[c]-scores[stat]
            scores[c+'-'+diff]=scores[c]-scores[diff]
        print('score,observed,fraction>=,per_bin>=,control_median,q025,q975')
        for name,v in scores.items():
            print(name,*(f'{x:.5f}'for x in (v[m],(v[ok]>=v[m]).mean(),(v[grid]>=v[m]).mean(),
                                              *np.quantile(v[ok],[.5,.025,.975]))))
        if len(adj):
            nearcorr=ranks(z[adj]) @ ranks(z[[m]]).T
            top=adj[np.argsort(-abs(arr[adj,0]))[:20]]
            print('neighborhood 500kb: median profile r, top20 by abs(EDA2R) median r, same both median',
                  float(np.median(nearcorr)),float(np.median(ranks(z[top]) @ ranks(z[[m]]).T)),np.median(same[top]))


if __name__=='__main__':run(*sys.argv[1:])
