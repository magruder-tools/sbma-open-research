"""R09. Independent fixed-support, missing-outcome and numeric checks."""
from support import *
from scipy.optimize import nnls


def all_supports(y,k):
    # Fit the centered negative outcome as a nonnegative combination
    # of every possible set of k indicator columns.
    n=len(y)
    D=np.eye(n)-1/n
    q=(y.mean()-y)/sqrt(ss(y))
    residual=min(nnls(D[:,subset],q)[1] for subset in itertools.combinations(range(n),k))
    return sqrt(max(0,1-residual**2))


def certify(y,m,k,target):
    # Reject squared correlations above target^2 by minimizing
    # high SS - (1-target^2) * total SS. No quadratic roots or sorting
    # of unknown high outcomes. They can be any real numbers here.
    n=m+len(y)
    vals=[]
    for j in range(min(m,k)+1):
        b=m-j
        a=y[k-j:]
        C=1-target*target
        base=(a @ a-a.sum()**2/(n-k))-C*(y @ y-y.sum()**2/n)
        if b:
            D=target**2*np.eye(b)-(1/(n-k)-C/n)*np.ones((b,b))
            f=np.full(b,a.sum()/(n-k)-C*y.sum()/n)
            if np.linalg.eigvalsh(D)[0]<=1e-13:return -math.inf
            base-=f @ np.linalg.solve(D,f)
        vals.append(base/ss(y))
    return min(vals)


def sim():
    rng=np.random.default_rng(1403)
    ntest=0
    for n in [6,7,9,12]:
        for trial in range(15):
            y=np.sort(rng.uniform(0,120,size=n))
            for k in range(1,min((n+1)//2,4)+1):
                peak=max_possible(y,0,k)
                assert abs(peak-all_supports(y,k))<1e-10
                # CV check at the optimal fit on each synthetic sample.
                assert peak<=sqrt(n/(n-1)*k/(n-k))*y.mean()/y.std(ddof=1)+1e-10
                ntest+=1
                for m in [1,2]:
                    if m>=n-k:continue
                    known=y[:-m]
                    r=max_possible(known,m,k)
                    assert r>=peak-1e-12
                    # Allow independent candidate missing values, not just
                    # the extremal one-parameter family used by support.py.
                    fill=rng.exponential(150,(100,m))
                    z=np.sort(np.hstack([np.broadcast_to(known,(100,len(known))),fill]),axis=1)
                    check=1-(n-k)*np.var(z[:,k:],axis=1)/(n*np.var(z,axis=1))
                    assert np.max(check)<=r*r+1e-10
    print(ntest,'synthetic fixed-support problems passed')


def main(path):
    sim()
    y=load(path)
    rows=[]
    for m in range(1,5):
        for k in range(1,8):
            safety=[]
            high=[]
            for ids in itertools.combinations(range(len(y)),m-1):
                v=np.delete(y,ids)
                ang=asin((sqrt(len(v))*2+sqrt(len(v)*m/N)*2)/sqrt(ss(v)))
                allowed=cos(acos(A)+ang)
                safety.append(certify(v,m,k,allowed))
                high.append(with_error(v,m,k,2,2)[1])
            ok=min(safety)>1e-9
            rows.append(dict(shared=N-m,above_limit=k,sets=len(safety),
                       quadratic_certificate=ok,stationary_point_exclusion=max(high)<A,
                       all_agree=bool(ok==(max(high)<A))))
    save(rows,'verification.csv')
    print('agreement',sum(item['all_agree'] for item in rows),'of',len(rows))
    for j in rows:
        if not j['all_agree']:print(j)


if __name__=='__main__':
    main(sys.argv[1])
