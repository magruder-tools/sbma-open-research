"""Outer bounds for change contrasts. All variables are aggregate means."""
from study import *
from scipy.optimize import linprog
from scipy.stats import t
def subset(c,k):
    r=(c.sd+.055)*sqrt((c.n-1)*(c.n-k)/(k*c.n))
    return max(c.lo-.055,c.m-.055-r),min(c.hi+.055,c.m+.055+r)
def limits(D,arm,end,n,model,eps):
    # 8 x 5 means: full baseline, baseline with summaries, paired baseline,
    # full follow-up, paired follow-up. Nesting is an assumption.
    I=np.eye(40).reshape(5,8,40);ranges=[]
    A=[];b=[]
    def add(q,lo,hi):
        A.extend([q,-q]);b.extend([hi,-lo])
    for j in range(5):
        for h in range(8):
            c=D[arm,0 if j<3 else end,h]
            r=[c.n,24,n,c.n,n][j]
            assert r<=c.n
            ranges.append(subset(c,r))
            if j in (1,2,4):
                f=24 if j==2 else c.n
                add(f*I[j-1,h]-r*I[j,h],(c.lo-.055)*(f-r),(c.hi+.055)*(f-r))
    first=np.array(W) @ I[1]
    delta=I[4]-I[2]
    q=np.array(W) @ delta
    if model:
        for h,w in enumerate(W):
            z=base[arm][h][0]+50*(sum(w)-1)
            add(first[h],z-.055-eps,z+.055+eps)
            z=(diff if end==24 else diff12)[arm][h][0]
            add(q[h],z-.055-eps,z+.055+eps)
    def bound(x):
        q=np.array(x) @ delta
        y=[linprog(s*q,A_ub=A,b_ub=b,bounds=ranges,method='highs') for s in (1,-1)]
        if any(not z.success for z in y):return np.full(2,np.nan)
        return np.array([y[0].fun,-y[1].fun])
    return bound
def axes():
    for k,x in enumerate(np.eye(8)):yield NAMES[k],x
    for tag,v in zip(('standard','Farivar','NHMS oblique','NHMS orthogonal'),(W,F,B,U)):
        for name,w in zip(('PCS','MCS'),v):
            yield tag+' '+name,w
            if tag=='standard':
                yield name+' from first four domains',w[:4]+(0,)*4
                yield name+' from last four domains',(0,)*4+w[4:]
    yield 'unweighted first four',(.25,)*4+(0.,)*4
    yield 'unweighted last four',(0.,)*4+(.25,)*4
    yield 'unweighted social, emotional role, mental health',(0.,)*5+(1/3,)*3
def profile(D):
    V=vectors(D)
    # v, plausible pairs (12m counts conditional, for sensitivity only)
    for v,counts in [(24,(22,21)),(24,(21,20)),(24,(23,21)),(12,(22,20)),(12,(21,19))]:
        for mode,model,eps in [('only_domains',False,0),('conventional',True,0),('allow_half',True,.50)]:
            lp=[limits(D,i,v,n,model,eps) for i,n in enumerate(counts)]
            for tag,x in axes():
                z0=dot(x,V[1,0]-V[0,0]); z1=dot(x,V[1,v]-V[0,v])
                p,a=[h(x) for h in lp]
                lo,hi=a-p[::-1]
                yield dict(visit=v,pairs_placebo=counts[0],pairs_active=counts[1],scenario=mode,
                           contrast=tag,cross_section_difference=z1,unmatched_change=z1-z0,
                           placebo_change_lo=p[0],placebo_change_hi=p[1],active_change_lo=a[0],active_change_hi=a[1],
                           contrast_lo=lo,contrast_hi=hi)
def base_sensitivity(D):
    V=vectors(D)
    for v in (0,12,24):
        for arm in (0,1):
            for tag,w in zip(('PCS','MCS'),W):
                first=dot(w[:4],V[arm,v][:4]-50)
                second=dot(w[4:],V[arm,v][4:]-50)
                yield dict(visit=v,arm=['placebo','active'][arm],axis=tag,first4=first,last4=second,
                            predicted=50+first+second,same_n=len({D[arm,v,k].n for k in range(8)})==1)
def check_role(D):
    for tval in (12,24):
        p,a=[D[i,tval,6] for i in range(2)]
        v=[c.sd**2/c.n for c in [p,a]]
        df=sum(v)**2/sum(x*x/(c.n-1) for x,c in zip(v,[p,a]))
        sp=sqrt(sum((c.n-1)*c.sd**2 for c in [p,a])/(p.n+a.n-2)*(1/p.n+1/a.n))
        yield dict(visit=tval,contrast=a.m-p.m,welch=2*t.sf(abs(a.m-p.m)/sqrt(sum(v)),df),
                   equal=2*t.sf(abs(a.m-p.m)/sp,p.n+a.n-2),published={12:.7,24:.3}[tval])
if __name__=='__main__':
    D=ratings()
    save('visit',base_sensitivity(D))
    save('role',check_role(D))
    save('bounds',profile(D))
