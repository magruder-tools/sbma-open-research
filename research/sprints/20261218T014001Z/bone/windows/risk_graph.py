"""B10c. Integer feasibility of aggregate life tables consistent with a published KM plot.
Only summary bounds, no output of table paths or any inferred participant records.
"""
from curves import paths,transform,stairs,np
from windows import save
from collections import defaultdict,Counter
from math import sqrt,erfc,comb
from functools import lru_cache
@lru_cache(maxsize=None)
def direct(total,risk,events):
    # Directly sum every possible hypergeometric cell by integer arithmetic.
    p=[comb(risk,i)*comb(total-risk,events-i) for i in range(events+1)]
    t=sum(p)
    assert t==comb(total,events)
    s=sum(j*v for j,v in enumerate(p))
    q=sum(j*j*v for j,v in enumerate(p))
    return s/t,(t*q-s*s)/(t*t)
def constraints(D,two=False,marker=False):
    tx,ty=transform(D,5,7,0,20,two)
    groups=[]
    for line,marks,n,total,risk in [(13,[14],109,42,[109,105,95,49,3]),(9,[10,11,12],21,3,[21,20,20,11,1])]:
        xs=stairs(D,line,tx,ty)
        ages={round(x):float(1-c) for x,b,c in xs}
        assert len(ages)==len(xs) and max(abs(round(x)-x) for x,_,_ in xs)<.22
        items=[q for j in marks for q in D[j]['items']]
        centers=[(tx((p.x+q.x)/2),ty(p.y)) for _,p,q in items if p.y==q.y]
        assert max(abs(x-round(x)) for x,y in centers)<.22
        ctimes=set(round(x) for x,y in centers)
        assert len(ctimes)==len(centers)
        # Overplotted symbols do not imply censor multiplicities.
        groups.append(dict(center={round(x):float(1-y) for x,y in centers} if marker else {},init=n,dtotal=total,events=ages,censors=ctimes,risks=dict(zip(range(0,81,20),risk))))
    times=sorted(set.union(*(set(d[k]) for d in groups for k in ('events','censors','risks'))))
    return times,groups
def before(group,t,risk,d,eps):
    # Bounds on survival just before a tied age. Optional censor centers assumed at mid-step.
    minp,maxp=0.,1.
    frac=d/risk if d else 0.
    if d:
        s=group['events'][t]
        assert frac<1.
        minp=(s-eps)/(1-frac)
        maxp=(s+eps)/(1-frac)
    if t in group['center']:
        c=group['center'][t]
        minp=max(minp,(c-eps)/(1-frac/2))
        maxp=min(maxp,(c+eps)/(1-frac/2))
    return minp,maxp
def links(t,group,state,lo,hi,eps):
    remain,seen=state
    if t in group['risks'] and remain!=group['risks'][t]:return
    n=group['init']
    need=group['dtotal']-seen
    cf=group['censors']
    req_events=sum(x>t for x in group['events'])
    req_cens=sum(x>t for x in cf)
    # At a visible censoring age at least one person exits. At a step at least one event occurs.
    cmax=remain-need-req_cens
    for c in (range(1,cmax+1) if t in cf else [0]):
        if c>cmax:continue
        for d in (range(1,need-req_events+1) if t in group['events'] else [0]):
            if d>remain-c:continue
            l,h=before(group,t,remain,d,eps)
            q=(remain-d)/remain if d else 1.
            lower=max(lo,l)*q;upper=min(hi,h)*q
            if lower>upper:continue
            yield (remain-d-c,seen+d),lower,upper
def graph(times,group,eps):
    # Merge compatible survival ranges conservatively by hull. Track only counts and survival bounds.
    init=(group['init'],0)
    frontier={init:(1.,1.)}
    edges=[]
    for tt in times:
        new={};edge=defaultdict(list)
        for s,(a,b) in frontier.items():
            for h,lo,hi in links(tt,group,s,a,b,eps):
                edge[s].append(h)
                if h not in new:new[h]=(lo,hi)
                else:new[h]=min(new[h][0],lo),max(new[h][1],hi)
        edges.append(edge)
        frontier=new
    states={(0,group['dtotal'])}
    for k in reversed(range(len(times))):
        e={s:[h for h in v if h in states] for s,v in edges[k].items()}
        edges[k]={s:v for s,v in e.items() if v}
        states=set(edges[k])
    return edges
def size(E):
    n=[len(k) for k in E]
    if not min(n):return 0,0
    counts={s:1 for s in E[0]}
    for e in E:
        nxt=Counter()
        for s,v in e.items():
            for h in v:
                nxt[h]+=counts[s]
        counts=nxt
    return max(n),sum(counts.values())
def log_pair(x,y,i,j):
    # U = expected minus observed events in controls. Standard Mantel-Haenszel variance.
    r,s=x[0],y[0]
    a,b=i[1]-x[1],j[1]-y[1]
    total=r+s
    d=a+b
    if total<2 or s==0 or r==0:return 0.,0.
    return d*s/total-b,d*r*s*(total-d)/(total*total*(total-1))
def bounds(E,F):
    if not E[0] or not F[0]:return None
    start=(next(iter(E[0])),next(iter(F[0])))
    ranges={start:(0.,0.,0.,0.)}
    for e,f in zip(E,F):
        new={}
        for (x,y),(a,b,c,d) in ranges.items():
            for i in e[x]:
                for j in f[y]:
                    u,v=log_pair(x,y,i,j)
                    k=(i,j)
                    z=(a+u,b+u,c+v,d+v)
                    if k in new:
                        r=new[k]
                        z=min(r[0],z[0]),max(r[1],z[1]),min(r[2],z[2]),max(r[3],z[3])
                    new[k]=z
        ranges=new
    assert len(ranges)==1
    a,b,c,d=next(iter(ranges.values()))
    assert a>0 and c>0
    return dict(U_lo=a,U_hi=b,V_lo=c,V_hi=d,p_lo=erfc(b/sqrt(2*c)),p_hi=erfc(a/sqrt(2*d)))
def merge(z):
    u=[]
    for a,b in sorted(z):
        if not u or a>u[-1][1]:u.append((a,b))
        else:u[-1]=u[-1][0],max(u[-1][1],b)
    return u
def feasible(T,G,e,eps):
    # Propagate the exact union of admissible survival intervals backwards.
    back=[{(0,G['dtotal']):[(0.,1.)]}]
    for k in reversed(range(len(T))):
        nt=defaultdict(list)
        for s,v in e[k].items():
            for h in v:
                d=h[1]-s[1]
                for lo,hi in back[-1].get(h,[]):
                    l,r=before(G,T[k],s[0],d,eps)
                    q=(s[0]-d)/s[0] if d else 1.
                    a=max(lo/q,l,0.)
                    b=min(hi/q,r,1.)
                    if a<=b:nt[s].append((a,b))
        back.append({s:merge(w) for s,w in nt.items()})
    return back[::-1]
def within(p,z):
    return any(a<=p<=b for a,b in z)
def possible(G,b):
    return within(1.,b[0].get((G['init'],0),[]))
def choices(g,t,x,S,e,b,eps):
    for y in e[x]:
        d=y[1]-x[1]
        nextS=S*((x[0]-d)/x[0]) if d else S
        if d and abs(nextS-g['events'][t])>eps:continue
        if t in g['center'] and abs((S+nextS)/2-g['center'][t])>eps:continue
        if within(nextS,b.get(y,[])):yield y,nextS
def trial(T,G,E,B,eps,which,rng,summary=None):
    # Artificial grouped trajectories used only as existence checks.
    x=[(g['init'],0)for g in G];S=[1.,1.];u=v=0.;errors=[0.,0.]
    check_u=0.;check_v=0.;mark=0.
    for k,t in enumerate(T):
        z=[];nxt=[]
        for j in (0,1):
            g=G[j]
            if t in g['risks']:assert x[j][0]==g['risks'][t]
            a=list(choices(g,t,x[j],S[j],E[j][k],B[j][k+1],eps))
            assert a
            idx=which[j] if which else rng.randrange(len(a))
            y,ys=a[idx]
            z.append(y);nxt.append(ys)
            d=y[1]-x[j][1]
            c=x[j][0]-y[0]-d
            assert (c>0)==(t in g['censors']) and (d>0)==(t in g['events'])
            if t in g['center']:mark=max(mark,abs((S[j]+ys)/2-g['center'][t]))
            if d:errors[j]=max(errors[j],abs(ys-g['events'][t]))
        a,b=log_pair(*x,*z)
        u+=a;v+=b
        # Algebraically different arm and expression for the hypergeometric moments.
        risk=x[0][0];total=risk+x[1][0]
        delta=z[0][1]-x[0][1];events=delta+z[1][1]-x[1][1]
        if total>1 and events:
            qe,qv=direct(total,risk,events)
            check_u+=delta-qe
            check_v+=qv
        if summary is not None:
            summary(t,u,v,z[0][1],z[1][1])
        x=z;S=nxt
    assert all(s==(0,g['dtotal']) for s,g in zip(x,G))
    assert mark<=eps and max(errors)<=eps and abs(check_u-u)<1e-10 and abs(check_v-v)<1e-10
    return (erfc(u/sqrt(2*v)),u,v,*errors,mark)
def examples(T,G,E,ep,n=2000):
    import random
    rng=random.Random(3239)
    B=[feasible(T,g,e,ep) for g,e in zip(G,E)]
    assert all(possible(g,b) for g,b in zip(G,B))
    modes=[(i,j) for i in [0,-1] for j in [0,-1]]+[None]*n
    values=[trial(T,G,E,B,ep,mode,rng) for mode in modes]
    l=min(values);h=max(values);m=min(values,key=lambda x:abs(x[0]-.044))
    return [dict(select=label,p=value[0],U=value[1],V=value[2],max_error_SBMA=value[3],max_error_control=value[4],marker_error_if_constrained=value[5] if G[0]["center"] else "") for label,value in [('low_found',l),('closest_to_printed',m),('high_found',h)]]
def main():
    D=paths();outer=[];found=[]
    for mode in [False,True]:
        for marker in [False,True]:
            T,G=constraints(D,mode,marker)
            for eps in [.001,.0011,.0012,.0013,.00135,.0014,.0015,.00175,.002,.003,.005,.007,.01]:
                E=[graph(T,g,eps) for g in G]
                ok=all(possible(g,feasible(T,g,e,eps)) for g,e in zip(G,E))
                tag=dict(ticks='endpoints' if mode else 'all',center=marker,tolerance=eps)
                ob=bounds(*E)
                if ob is None:ob=dict.fromkeys(['U_lo','U_hi','V_lo','V_hi','p_lo','p_hi'],'')
                outer.append(dict(**tag,compatible=ok,**ob))
                if ok and eps in [.0012,.00135,.0015,.002,.003,.005]:
                    for r in examples(T,G,E,eps,500):
                        assert ob['p_lo']-1e-10<=r['p']<=ob['p_hi']+1e-10
                        found.append(dict(**tag,**r))
    save('logrank_bounds',outer)
    save('logrank_examples',found)
if __name__=='__main__':main()
