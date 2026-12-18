"""Regression summary consistency check. No individual rows."""
import numpy as np, scipy.stats as st,scipy.optimize as so
b=np.array([.00110,-.00896,-.09265,-.00948,-.09300])
p=np.array([.4696,.0454,.2107,.8555,.0434])
base=-.08459
V=104*26.5*(base/st.t.isf(.0277/2,104))**2
tval=st.t.isf(p/2,100)
def errors(x,arr,ns,output=False):
 a0,a1,a2,a3,a4,age,bmi,hA,adj=x
 beta=b.copy()
 beta[0]+=.000005*adj
 varwanted=(beta/tval)**2
 hB=(base-beta[4]-beta[0]*hA-beta[2]*6/53+beta[3]*8/53)/beta[1]
 h=np.array([hA,hB,6/53,-8/53])
 sd=np.sqrt([ns*((10.7+age)**2+(14.9+age)**2),2*ns*(4.5+bmi)**2,374/53,760/53])
 R=np.eye(4)
 R[np.triu_indices(4,1)]=[a0,a1,a2,a3,a4,arr/(sd[2]*sd[3])]
 R+=np.triu(R,1).T
 W=R*sd[None,:]*sd[:,None]
 w0=np.linalg.inv(W)
 score=beta[:4]
 F=score @ W @ score
 mse=(V-F)/100
 achieved=mse*np.r_[np.diag(w0),1/26.5+h @ w0 @ h]
 e=np.r_[achieved/varwanted-1,max(abs(hB+.1)-.099,0)]
 if output:return e,W,score,mse,h,beta,R
 return e
if __name__=='__main__':
 rng=np.random.default_rng(292)
 for ns in [52,53]:
    lo=np.r_[np.repeat(-.44,5),-.0499,-.0499,14.9001,-.999]
    hi=np.r_[np.repeat(.44,5),.0499,.0499,15.0999,.999]
    best=1
    # Free correlations, rounding perturbations and any possible diabetes/smoking overlap.
    # Only the accuracy of a compatible summary system is output.
    for _ in range(7):
     for arr in np.arange(7)-48/53:
        x0=np.r_[rng.uniform(-.2,.2,5),0,0,15,0]
        val=so.least_squares(errors,x0,bounds=(lo,hi),args=(arr,ns),max_nfev=50,ftol=1e-12,gtol=1e-11)
        v=abs(val.fun).max()
        if v<best:
           e,W,score,mse,h,beta,R=errors(val.x,arr,ns,True)
           if np.linalg.eigvalsh(R).min()>0 and mse>0 and abs(h[1]+.1)<.1:
              best=v
        if best<1e-7:break
     if best<1e-7:break
    assert best<1e-6
    print('SD divisor',ns, 'relative error < 1e-6, positive definite')
