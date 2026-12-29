"""Exact counterfactual distribution. Use g++ with C++17 and Python dependencies."""
from common import *
from itertools import permutations
from scipy.stats import rankdata
from tempfile import TemporaryDirectory
import subprocess as sp

def inputs_from_doc(root):
    doc=article(root,3543907)
    d=doc[2].get_drawings()
    pts=sorted(((r['rect'].x0+r['rect'].x1)/2,(r['rect'].y0+r['rect'].y1)/2)
        for r in d if r['type']=='f' and 4<r['rect'].width<6 and 4<r['rect'].height<6)
    assert len(pts)==13
    px,py=np.array(pts).T
    xt=np.array(sorted(r['rect'].x0 for r in d if r['rect'].width<.1 and 2.9<r['rect'].height<3 and r['rect'].y0>350))
    x=np.polyval(np.polyfit(xt,np.arange(2,17,2),1),px)
    t=np.array([-float(s.rstrip('‡')) for a,b,_,_,s,*_ in doc[1].get_text('words') if 380<a<406 and 443<b<670])
    assert len(t)==14 and sum(t>0)==13
    t=np.sort(t[t>0])[np.argsort(np.argsort(-py))]
    return x,t

def exact(exe,x,t,insert_at=0):
    n=len(x)
    a=(x*t)[None,:]/(x[:,None]*100)
    stream=f'{n} {insert_at}'+'\n'+' '.join(format(v,'.17g') for v in a.flat)
    proc=sp.run([str(exe)],input=stream,capture_output=True,text=True,check=True)
    h=np.array([int(z.split()[1]) for z in proc.stdout.strip().splitlines()])
    def offset(v):
        d=np.insert(v,insert_at,-1.) if insert_at else v
        return int(sum((np.argsort(np.argsort(d))-np.arange(len(d)))**2)/2)
    obs=offset(t)
    assert h[obs]>=1 and h.sum()<=math.factorial(n)
    assert (np.diff(x)>0).all()
    if n<=8:
        direct=np.zeros(len(h),int)
        for p in permutations(range(n)):
            v=a[np.arange(n),p]
            if np.max(v)>1:continue
            direct[offset(v)]+=1
        assert np.array_equal(h,direct)
    return h,obs

def first_moment(x,t,insert_at):
    """Independent sum across labeled pairs, weighted by the number of compatible completions."""
    import itertools
    n=len(x)
    loss=x*t/100
    a=loss[None,:]/x[:,None]
    def complete(omit):
        elig=(a<=1)
        for i,j in omit:
            if a[i,j]>1:return 0
            elig[:,j]=False
        v=np.delete(elig.sum(axis=1),[i for i,j in omit])
        return math.prod(max(0,int(u)-r) for r,u in enumerate(v))
    score=complete([])*(insert_at*(insert_at+1)//2)
    for i,k in itertools.combinations(range(n),2):
        w=k-i+int(i<insert_at<=k)
        for j,l in itertools.permutations(range(n),2):
            if a[i,j]>a[k,l]:score+=w*complete([(i,j),(k,l)])
    return score

def run(root,out):
    x,t=inputs_from_doc(root)
    with TemporaryDirectory() as d:
        prog=Path(d).resolve()/'conditional'
        sp.run(['g++','-std=c++17','-O3',str(HERE/'conditional.cpp'),'-o',str(prog)],check=True)
        rows=[];hist=[]
        for insert,note in [(0,'visible'),(6,'additional_fixed_rank7')]:
            for n in (5,7,8):exact(prog,x[:n],t[:n],min(n,insert))
            h,obs=exact(prog,x,t,insert)
            n=len(x);total=h.sum()
            # Check count as the permanent of a binary staircase matrix.
            fits=(x*t)[None,:]<=x[:,None]*100
            assert total==math.prod(int(v)-j for j,v in enumerate(fits.sum(axis=1)))
            check=first_moment(x,t,insert)
            assert check==np.arange(len(h))@h
            m=n+int(insert>0)
            rho=lambda s:1-12*s/(m*(m*m-1))
            def q(p):return rho(len(h)-1-np.searchsorted(np.cumsum(h[::-1]),p*total))
            hist.extend(dict(scenario=note,score=i,rho=rho(i),assignments=v) for i,v in enumerate(h))
            rows.append(dict(scenario=note,n=m,all_orders=math.factorial(n),compatible=total,
                observed=rho(obs),p025=q(.025),median=q(.5),p975=q(.975),strictly_below=h[obs+1:].sum(),
                equal=h[obs],fraction_at_or_below=h[obs:].sum()/total,first_moment_sum=check))
            print(rows[-1],flush=True)
    save(out,'conditional_hist',hist)
    save(out,'conditional_summary',rows)
if __name__=='__main__':run(*inputs())
