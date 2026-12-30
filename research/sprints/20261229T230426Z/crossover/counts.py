"""Possible event counts under simultaneous S4 and S6 change-moment constraints."""
from tables import *
from functools import lru_cache
import subprocess
from tempfile import TemporaryDirectory
from itertools import permutations
from scipy.stats import fisher_exact
metrics=['M_better','equal','P_better','M_ahead_ge2','P_ahead_ge2','M_ahead_ge3',
         'M_gain','P_gain','M_decline','P_decline','M_gain_alone','P_gain_alone','both_gain']

def moment(n,mu,sd,tol=.0055):
    # Sum is unique to within printed precision. Sum of squares has same parity.
    s=round(n*mu)
    assert abs(s/n-mu)<=.0050001
    qlo=(n-1)*(sd-tol)**2+s*s/n;qhi=(n-1)*(sd+tol)**2+s*s/n
    return [(s,k) for k in range(math.ceil(qlo-1e-10),math.floor(qhi+1e-10)+1) if (k-s)%2==0]
@lru_cache(None)
def hists(n,S,Q,low=-100):
    if n<0 or n*Q<S*S or n*low>S or (S-Q)%2:return ()
    if n==0:return ((),) if S==Q==0 else ()
    if n==1:return ((S,),) if S*S==Q else ()
    return tuple((a,)+t for a in range(max(low,-math.isqrt(Q)),S//n+1) for t in hists(n-1,S-a,Q-a*a,a))

def bits(p,m):
    d=m-p
    return np.array([d>0,d==0,d<0,d>=2,d<=-2,d>=3,m>0,p>0,m<0,p<0,m>0 and p<=0,
                     p>0 and m<=0,m>0 and p>0],int)

def python_reference(n,p,m,low,high):
    # Independent multiset enumeration + all assignments, including repeated values.
    records={}
    for a in hists(n,*p):
        for b in hists(n,*m):
            for u in set(permutations(b)):
                q=sum((y-x)**2 for x,y in zip(a,u))
                if not low<=q<=high:continue
                w=sum(bits(x,y) for x,y in zip(a,u))
                records.setdefault(q,[]).append(w)
    return {q:np.stack((np.min(rows,0),np.max(rows,0)),axis=1) for q,rows in records.items()}

def solve(prog,n,p,m,low,high):
    s=' '.join(str(int(v)) for v in (n,*p,*m,low,high))
    proc=subprocess.run([str(prog)],input=s+'\n',check=True,text=True,capture_output=True)
    z={}
    for line in proc.stdout.splitlines():
        row=[int(v) for v in line.split()]
        z[row[0]]=np.array(row[1:]).reshape((len(metrics),2))
    if n<=5:
        check=python_reference(n,p,m,low,high)
        assert check.keys()==z.keys() and all(np.array_equal(check[k],v) for k,v in z.items())
    return z

def merge(s):
    return np.stack([np.min(s,axis=0)[:,0],np.max(s,axis=0)[:,1]],axis=1)

def run(cache,out):
    data=read(cache)
    rows=[];diag=[];checks=[];first=[]
    with TemporaryDirectory() as p:
        prog=Path(p).resolve()/'count'
        subprocess.run(['g++','-std=c++17','-O3',str(HERE/'count.cpp'),'-o',str(prog)],check=True)
        for key in ('ALSFRS_R','SBMAFRS','cycles_cold','cycles_room'):
            t,printed,q,main,coef,cp=data[key]
            def one(n,values,term):
                v=moment(n,*values)
                assert len(v)==1,(key,term,v)
                a,b=v[0]
                sd=math.sqrt((b-a*a/n)/(n-1))
                diag.append(dict(endpoint=key,stat=term,n=n,exact_two_decimal_compatible=bool(moment(n,*values,.005)),
                         printed_sd=values[1],implied_sd=sd,sd_abs_error=abs(sd-values[1])))
                return np.array([a,b],int)
            group=[one(10,t[j,i,2],a+f'_period{i+1}') for j,a in enumerate(['P','M']) for i in (0,1)]
            zp,wp,zm,wm=group
            hp,hm,hd=[one(5,q[j,0],a+'_prior') for j,a in enumerate(['P','M','D'])]
            np_,nm,nd=[one(15,q[j,1],a+'_no_prior') for j,a in enumerate(['P','M','D'])]
            tp,tm,td=[one(20,q[j,2],a+'_all') for j,a in enumerate(['P','M','D'])]
            assert np.array_equal(hp+np_,tp) and np.array_equal(hm+nm,tm) and np.array_equal(hd+nd,td)
            assert np.array_equal(zp+wp,tp) and np.array_equal(zm+wm,tm)
            assert hd[0]==hm[0]-hp[0] and nd[0]==nm[0]-np_[0] and td[0]==tm[0]-tp[0]
            H=solve(prog,5,hp,hm,hd[1],hd[1])[hd[1]]
            A=solve(prog,5,wp-hp,zm-hm,0,nd[1])
            B=solve(prog,10,zp,wm,max(0,nd[1]-max(A)),nd[1]-min(A))
            pairs=[(x,B[nd[1]-v]) for v,x in A.items() if nd[1]-v in B]
            assert len(pairs)
            allstars=merge([H+a+b for a,b in pairs])
            beforeM=merge([H+a for a,b in pairs])
            beforeP=merge([b for a,b in pairs])
            for tag,sol,n in [('all',allstars,20),('M_first_sequence',beforeM,10),('P_first_sequence',beforeP,10)]:
                for m,(low,high) in zip(metrics,sol):
                    rows.append(dict(endpoint=key,sample=tag,n=n,event=m,minimum=low,maximum=high))
            for event,i,j in [('gain',6,7),('decline',8,9)]:
                vals=[(x,y) for a,b in pairs for x in range((H+a)[i,0],(H+a)[i,1]+1)
                      for y in range(b[j,0],b[j,1]+1)]
                fp=[fisher_exact([[x,10-x],[y,10-y]]).pvalue for x,y in vals]
                first.append(dict(endpoint=key,event=event,first_M_min=beforeM[i,0],first_M_max=beforeM[i,1],
                                  first_P_min=beforeP[j,0],first_P_max=beforeP[j,1],
                                  diff_min=min(x-y for x,y in vals),diff_max=max(x-y for x,y in vals),
                                  fisher_outer_min=min(fp),fisher_outer_max=max(fp)))
            # Analytic lower bound using just S and Q, for comparison.
            # S <= sum positive values <= sqrt(n_positive * Q). S positive here.
            weak=math.ceil(td[0]**2/td[1])
            assert weak<=allstars[0,0]
            checks.append(dict(endpoint=key,positive_total_D=td[0],squared_total_D=td[1],
                  marginal_lower=weak,combined_lower=allstars[0,0],combined_upper=allstars[0,1],
                  distinct_splits_of_second_moment=len(pairs)))
            print(key,checks[-1],first[-2],flush=True)
    save(out,'count_bounds',rows);save(out,'count_precision',diag);save(out,'count_checks',checks)
    save(out,'first_period',first)
if __name__=='__main__':run(*inputs())
