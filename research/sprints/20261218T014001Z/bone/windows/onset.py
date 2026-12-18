"""B10d. Apply eligibility constraints to Figure 3; report only aggregate implications."""
from risk_graph import constraints,graph,feasible,possible,transform,stairs,paths,save
def duration(D,two,marker,n,d):
    tx,ty=transform(D,16,18,-30,10,two)
    u=stairs(D,20,tx,ty)
    ms=[(tx(p.x),ty((p.y+q.y)/2)) for _,p,q in D[21]['items'] if p.x==q.x]
    centers={round(x):float(1-y) for x,y in ms}
    events={round(x):float(1-y) for x,b,y in u}
    assert max(abs(x-round(x)) for x,y in ms)<.22
    assert max(abs(x-round(x)) for x,b,y in u)<.22
    assert len(centers)==len(ms) and len(events)==len(u)
    assert min(centers)==0
    G=dict(init=n,dtotal=d,center=centers if marker else {},censors=set(centers),
           events=events,risks=dict(zip(range(-30,31,10),[105,104,103,99,80,24,6])))
    times=sorted(set(events)|set(centers)|set(G['risks']))
    return times,G,u
def event_range(T,g,e,target):
    # Outer ranges from the graph. A singleton fixes that count if some path is feasible.
    k=max(i for i,t in enumerate(T) if t<=target)
    r=sorted(set(y[1] for L in e[k].values() for y in L))
    return {'count_through_'+str(target)+'_'+k:v for k,v in [('lo',r[0]),('hi',r[-1])]}
def conditional(u):
    def f(k):return max(c for x,b,c in u if x<=k)
    for start in [-.25,.25]:
        for end in [9.75,10.25,20.25,30.25]:
            a=f(start);b=f(end)
            row=dict(start=start,end=end,F_start=a,F_end=b,landmark=(b-a)/(1-a))
            assert abs(row['landmark']-(1-(1-b)/(1-a)))<1e-10
            for eps in [.002,.003]:
                row['lo_'+str(eps)]=(b-a-2*eps)/(1-a-eps)
                row['hi_'+str(eps)]=(b-a+2*eps)/(1-a+eps)
            yield row
def main():
    D=paths()
    duration_rows=[];age_rows=[];ms=[]
    for two in [False,True]:
        for marker in [True,False]:
            mode=dict(axis='endpoints' if two else 'all',centers=marker)
            T,GG=constraints(D,two,marker)
            for n,d in [(109,42),(108,41),(108,42),(109,41)]:
                dx,g,u=duration(D,two,marker,n,d)
                if marker and n==109 and d==42:
                    ms.extend([dict(axis=mode['axis'],**q) for q in conditional(u)])
                for eps in [.0012,.0015,.002,.003,.005,.008,.01]:
                    at=dict(**mode,n=n,first_events=d,tolerance=eps)
                    if n==109 and d==42:
                        G=GG[0]
                        eg=graph(T,G,eps)
                        ok=possible(G,feasible(T,G,eg,eps))
                        app={}
                        for t in [50,51,52]:
                            app.update(event_range(T,G,eg,t) if ok else
                                       {'count_through_'+str(t)+'_'+s:'' for s in ['lo','hi']})
                        age_rows.append(dict(**at,compatible=ok,**app))
                    # Necessary bound before onset with no earlier censoring.
                    if abs(1-g['risks'][0]/n-max(c for x,b,c in u if x<-.25))>eps:
                        ok=False
                    else:
                        eg=graph(dx,g,eps)
                        ok=possible(g,feasible(dx,g,eg,eps))
                    app={}
                    for t in [-1,0,9,10,11]:
                        app.update(event_range(dx,g,eg,t) if ok else
                                   {'count_through_'+str(t)+'_'+s:'' for s in ['lo','hi']})
                    duration_rows.append(dict(**at,compatible=ok,**app))
    save('onset',duration_rows);save('age',age_rows);save('conditional',ms)
if __name__=='__main__':main()
