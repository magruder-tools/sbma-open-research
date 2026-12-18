"""Independent implementation for selected H01 results. Requires pyreadstat and the local public XPT files."""
import sys,csv,hashlib,math
from pathlib import Path
from collections import Counter
import numpy as np
from scipy.optimize import root as solve
import pyreadstat
dir=Path(__file__).resolve().parent
def other(folder):
    # Separate XPORT library, unweighted row checks and direct keyed alignment.
    verify={x['file']:x['sha256'] for x in csv.DictReader((dir.parent/'T19'/'manifest.csv').open())}
    def table(name,cols):
        fp=Path(folder)/name
        assert hashlib.sha256(fp.read_bytes()).hexdigest()==verify[name]
        data,_=pyreadstat.read_xport(str(fp),usecols=['SEQN']+cols)
        return data.set_index('SEQN',verify_integrity=True)
    a=table('DEMO_L.xpt',['RIAGENDR','RIDAGEYR','SDMVPSU','SDMVSTRA'])
    b=table('TST_L.xpt',['LBDTSTSI','LBXLUH','WTPH2YR'])
    a=a.join(b,how='inner',validate='one_to_one').dropna()
    a=a[(a.RIAGENDR==1)&a.RIDAGEYR.between(27,78)&(a.WTPH2YR>0)]
    assert len(a)==2168
    y=(a.LBDTSTSI*a.LBXLUH).to_numpy()
    age=a.RIDAGEYR.to_numpy()
    def check(w):
        w=w/w.sum()
        # Independent numerical root on centered age and squared age.
        def evaluate(g):
            raw=w*np.exp(g[0]*(age-57.3)+g[1]*(age-57.3)**2)
            return raw/raw.sum()
        def F(g):
            q=evaluate(g)
            return [np.dot(q,age)-57.3,np.dot(q,(age-57.3)**2)-10.2**2]
        sol=solve(F,[0,0])
        assert sol.success and np.max(np.abs(F(sol.x)))<1e-6
        q=evaluate(sol.x)
        return np.array([q.dot(v) for v in [y,y>138,y>120]])
    w=a.WTPH2YR.to_numpy()
    est=check(w)
    psu=a.SDMVPSU.to_numpy()
    s=a.SDMVSTRA.to_numpy()
    # Balanced half samples in pairs of masked PSUs, averaged over a Hadamard design.
    from scipy.linalg import hadamard
    strata=np.unique(s)
    assert len(strata)==15 and all(set(psu[s==h])=={1,2} for h in strata)
    replicates=[]
    for v in hadamard(16)[:,1:]:
        choose=1+(v[np.searchsorted(strata,s)]==1)
        replicates.append(check(w*(psu==choose)))
    brr=np.mean((np.array(replicates)-est)**2,axis=0)**.5
    label=['mean_product','above_138','above_120']
    prior={d['stat']:d for d in csv.DictReader((dir/'results'/'primary.csv').open()) if d['group']=='Italy_age'}
    for k,x,sd in zip(label,est,brr):
        assert abs(float(prior[k]['mean'])-x)<1e-6
        yield dict(stat=k,recalculated=x,linearized_SE=prior[k]['se'],jackknife_SE=prior[k]['se_jk'],BRR_SE=sd)
if __name__=='__main__':
    groups=list(other(sys.argv[1]))
    with (dir/'results'/'verify.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=groups[0].keys(),lineterminator='\n')
        w.writeheader();w.writerows(groups)
