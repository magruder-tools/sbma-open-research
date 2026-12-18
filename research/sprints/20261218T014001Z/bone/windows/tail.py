"""B10e. Age-limited score sensitivity and restricted areas. Uses grouped KM constraints."""
from risk_graph import paths,graph,feasible,trial,constraints,log_pair,transform,stairs,save,bounds
from math import erfc,sqrt
from scipy.stats import norm,chi2
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
import random
def pvalue(u,v):
    p=erfc(abs(u)/sqrt(2*v))
    assert abs(p-chi2.sf(u*u/v,1))<1e-10
    return p
def remove(p,v):
    z=norm.isf(p/2)
    return pvalue(z*sqrt(v)-1/3,v-2/9)
def envelope(vlo,vhi):
    # Over positive U, p is monotone at fixed V. For fixed p include both endpoints
    # and the interior stationary point of z' where sqrt(V)=2z/3.
    vals=[]
    for p in [.0435,.0445]:
        critical=(2*norm.isf(p/2)/3)**2
        grid=[vlo,vhi]+([critical] if vlo<critical<vhi else [])
        vals.extend([remove(p,v) for v in grid])
        assert norm.isf(p/2)*sqrt(vlo)>1/3
        for sign in (-1.,1.):
            test=minimize_scalar(lambda v:sign*remove(p,v),bounds=(vlo,vhi),method='bounded')
            assert test.fun>=min(sign*remove(p,v) for v in grid)-1e-8
    return dict(v_min=vlo,v_max=vhi,p_min=min(vals),p_max=max(vals))
def restricted(u,start,stop,rounding):
    A=[(round(t) if rounding else float(t),float(c)) for t,b,c in u]
    def F(k):return max([v for x,v in A if x<=k]or[0])
    splits=sorted(set([start,stop]+[x for x,v in A if start<x<stop]))
    area=sum((b-a)*(1-F(a))/(1-F(start)) for a,b in zip(splits,splits[1:]))
    check=quad(lambda t:(1-F(t))/(1-F(start)),start,stop,points=splits,epsabs=1e-9)[0]
    assert abs(area-check)<1e-7
    return float(area),float((F(stop)-F(start))/(1-F(start)))
def areas(D):
    for two in [False,True]:
        tx,ty=transform(D,5,7,0,20,two)
        for rounding in [True,False]:
            for start in [0,40]:
                for stop in [60,65,70,80]:
                    a,b=[restricted(stairs(D,j,tx,ty),start,stop,rounding) for j in (13,9)]
                    yield dict(axis='endpoints' if two else 'all',integer=rounding,start=start,through=stop,
                        years_SBMA=a[0],years_control=b[0],difference=a[0]-b[0],
                        displayed_at_end_SBMA=a[1],displayed_at_end_control=b[1])
def score(T,G,E,B,ep):
    rng=random.Random(3239)
    modes=[(i,j) for i in [0,-1] for j in [0,-1]]+[None]*500
    choices=[]
    for which in modes:
        series={}
        def record(t,u,v,i,j):series[t]=(u,v,i,j)
        p=trial(T,G,E,B,ep,which,rng,record)[0]
        choices.append((p,series))
    for label,select in [('low',min(choices,key=lambda z:z[0])),
        ('closest_to_printed',min(choices,key=lambda z:abs(z[0]-.044))),
        ('high',max(choices,key=lambda z:z[0]))]:
        p,q=select
        for cut in [40,50,60,65,70,80,85]:
            u,v,i,j=q[max(t for t in q if t<=cut)]
            yield dict(selected=label,full_p=p,through=cut,U=u,V=v,p=pvalue(u,v),
                events_SBMA=i,events_control=j)
def main():
    D=paths()
    T,G=constraints(D,False,True)
    E=[graph(T,g,.002) for g in G]
    B=[feasible(T,g,e,.002) for g,e in zip(G,E)]
    # Check model-independent ingredients in the graph.
    assert all(min(g['censors'])>20 for g in G)
    assert sum(g['init']-g['risks'][20] for g in G)==5
    assert all(20 not in g['events'] for g in G)
    late=sorted({t for g in G for t in g['events'] if t>80})
    assert len(late)==1
    last=late[0]
    assert not {t for t in G[1]['censors'] if 80<=t<last}
    assert sum(80<=t<last for t in G[0]['censors'])==1
    assert last in G[0]['censors'] and last in G[0]['events']
    k=T.index(last)
    changes=set()
    for x,a in E[0][k].items():
        for y,b in E[1][k].items():
            for i in a:
                for j in b:changes.add((x[0],y[0],*log_pair(x,y,i,j)))
    assert changes=={(2,1,1/3,2/9)}
    low=5*(20*109/129**2)*(120/124)+2/9
    high=45/4
    g=bounds(*E)
    simple=envelope(low,high)
    assert simple['p_min']>.05
    save('tail',[dict(assumptions='early_exits_and_final_step',**simple),
        dict(assumptions='plot_constraints',**envelope(g['V_lo'],g['V_hi']))])
    save('restricted_area',list(areas(D)))
    period=list(score(T,G,E,B,.002))
    for row in period:
        if row['through']==80:
            assert abs(row['p']-remove(row['full_p'],row['V']+2/9))<1e-10
    save('truncated_examples',period)
if __name__=='__main__':main()
