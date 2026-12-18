"""W14l. Exact pointwise check and two synthetic moment-level feasibility tests.
Neither inferred patient records nor actual domain profiles are generated.
"""
from study import *
from figure import chart
from sympy import symbols, Poly, Rational as Q, expand
def certify():
    # x=baseline, z=absolute change. Y=100 z/x. Bound the empirical average
    # of (x-b)(z-d) by a linear combination of known or bounded moments.
    x,z=symbols('x z')
    b,d,r=map(Q,['35.49','2.1','11.9255'])
    e=Q('.055')
    c=list(map(Q,['-45.34','-2.93415','.111833','30.62992','.532052','-9.21443']))
    # Rounded from a numerical search, checked independently using exact rationals.
    features=[1,x-b,(x-34)**2,z-d,(z-d)**2,100*z/x-r]
    residual=expand(sum(w*k for w,k in zip(c,features))-(x-b)*(z-d))
    p=Poly(residual,z)
    h,j,k=p.all_coeffs()
    # Quadratic is positive for all real z iff h>0 and 4hk-j²>0.
    det=Poly(expand(x*x*(4*h*k-j*j)),x)
    assert det.degree()==4 and h>0 and det.eval(16)>0
    rows=[]
    for lo,hi in [('15.5','58.5'),('14','61'),('4','76')]:
        nroots=det.count_roots(Q(lo),Q(hi))
        support_ok=nroots==0
        if lo=='15.5':assert support_ok
        for slack,tol in product(map(Q,['.16','.5']),map(Q,['.25','.5','1'])):
            # At least this much of the total energy around 34 is in the three omissions.
            short=max(0,21*(b-slack-34)-24*e)
            vb=(23*(Q('12.8')+e)**2+24*e**2-short**2/3)/21
            vd=Q(20,21)*(Q('6.1')+e)**2+e**2
            # Each feature at its adverse endpoint. Last term converts to covariance.
            upper=sum(w*u for w,u in zip(c,[1,-slack,vb,e,vd,-tol]))+slack*e
            rows.append(dict(min_baseline=lo,max_baseline=hi,roots=int(nroots),
                             tol_mean=float(slack),tol_percent=float(tol),certificate_ok=bool(support_ok),
                             max_cov=float(upper) if support_ok else '',
                             sign_forced=bool(support_ok and upper<0)))
    return rows
def synthetic(b,r,se,wide=False):
    # A three-band synthetic reference model. No real scores or weights fitted to individuals.
    # The omitted group's baseline mean is fixed by the full 24; its illustrative sample SD is 4.
    n=21;N=24;d=2.1;sd=6.1
    omitted=(N*34-n*b)/3
    vb=(23*12.8**2-24*n/3*(b-34)**2-2*4**2)/n
    if wide:
        # Counterexample after relaxing transport of the recruitment sample range.
        i,j=3,2
        low,high=4,76
        t=6.
        target=0
    else:
        i,j=5,5
        low,high=15.5,58.5
        t=b-sqrt(n*vb/(i+i*i/j))
        target=-40
    size=np.array([i,n-i-j,j]);weights=size/n
    assert low<=omitted-4 and omitted+4<=high
    f=(n*b-i*t)/(n-i)
    vq=n*(vb-i/(n-i)*(b-t)**2)/(n-i)
    x=np.array([t,f-sqrt(vq*j/(n-i-j)),f+sqrt(vq*(n-i-j)/j)])
    assert min(x)>=low and max(x)<=high
    # Solve band mean absolute changes for the target mean, mean fraction and covariance.
    m=np.linalg.solve(np.stack([weights,weights/x,weights*(x-b)]),[d,r,target])
    # Match two second moments by assigning nonnegative within-band variances to outer bands.
    E=np.array([d*d+20/21*sd**2,r*r+20*se**2])
    matrix=np.stack([weights,weights/x**2])
    var=np.zeros(3)
    var[[0,2]]=np.linalg.solve(matrix[:,[0,2]],E-matrix @ (m*m))
    assert min(var)>=0
    # Equal counts on either side of each mean, plus a center for an odd band, suffice.
    radius=np.sqrt(size*var/(2*(size//2)))
    assert min(x+m-radius)>6.1 and max(x+m+radius)<78.1
    mean=lambda v:np.dot(weights,v)
    constraints=[(n*mean(x)+3*omitted)/N-34,
                 n*mean((x-34)**2)+2*4**2+3*(omitted-34)**2-23*12.8**2,
                 mean(x)-b,mean(m)-d,mean(m/x)-r,mean((x-b)*m)-target,
                 mean((m-d)**2+var)-20/21*sd**2,mean((m/x-r)**2+var/x**2)-20*se**2]
    assert max(map(abs,constraints))<1e-8
    return dict(synthetic=True,min_allowed=low,max_allowed=high,target_covariance=target,
                moment_tests=len(constraints),max_numerical_error=max(map(abs,constraints)))
if __name__=='__main__':
    D=ratings();V=vectors(D)
    paired=calc(W[0],V[1,24])-2.1
    assert abs(paired-35.49)+.055*(1+sum(map(abs,W[0])))<=.16
    r,e=chart()[0,24,1][:2]
    assert abs(r-11.9255)<.00001
    save('certificate',certify())
    save('illustrations',[synthetic(paired,r/100,e/100,wide) for wide in [False,True]])
