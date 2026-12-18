"""Check deletion bounds by refitting artificial data with known sufficient statistics.
No study rows are inputs or outputs. Only the t value sets a scale.
"""
import numpy as np
from scipy.stats import ttest_ind
from delete import constants, N, DF

def check():
    rng=np.random.default_rng(20261218)
    t0=5.808039377
    largest=0
    count=0
    # Unit SE before deletion. Compare directly against refits on retained groups.
    for k in range(1,15):
        for i in range(k+1):
            j=k-i
            w0=np.repeat([1/N,-1/N],N)
            w=np.repeat([1/(N-i),0.,-1/(N-j),0.],[N-i,i,N-j,j])
            u=(w0-w)/np.linalg.norm(w0-w)
            a,b=constants(i,j); a=np.sqrt(a)
            R=np.sqrt(DF*N/2)
            target=min(t0/a,a/t0)
            z=rng.normal(size=2*N)
            s=z[:N-i];s-=s.mean()
            v=z[N:2*N-j];v-=v.mean()
            z[N-i:N]=0; z[2*N-j:]=0
            z/=np.linalg.norm(z)
            # Construct an extremizing vector in the residual subspace only.
            x=w0*N*t0/2+R*(target*u+np.sqrt(1-target**2)*z)
            pre=ttest_ind(x[:N],x[N:]).statistic
            post=ttest_ind(x[:N-i],x[N:2*N-j]).statistic
            lower=np.sqrt(max(t0*t0-a*a,0)/b)
            largest=max(largest,abs(pre-t0),abs(post-lower))
            assert abs(pre-t0)<1e-10 and abs(post-lower)<1e-10
            for _ in range(100):
                sim=rng.standard_t(3,2*N)
                sim[:N]-=sim[:N].mean();sim[N:]-=sim[N:].mean()
                sim*=R/np.linalg.norm(sim)
                sim+=w0*N*t0/2
                p,q=sim[:N-i],sim[N:2*N-j]
                d=p.mean()-q.mean()
                sse=sum((p-p.mean())**2)+sum((q-q.mean())**2)
                stat=abs(d)/np.sqrt(sse/(DF-k)*(1/len(p)+1/len(q)))
                assert d>=t0-a-1e-9 and stat>=lower-1e-9
                count+=1
    print('Artificial random checks',count,'Maximum refit error',largest)
if __name__=='__main__':check()
