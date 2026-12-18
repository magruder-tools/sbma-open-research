"""G19: public marginal checks, group bounds, and sensitivity to ties.
No joint records, no participant identifiers and no export of the source panels.
Run python3 -B g19.py /path/to/input-cache /path/to/new-output
"""
import numpy as np
from scipy.ndimage import binary_opening,label,find_objects
from PIL import Image
from collections import Counter
from itertools import combinations, combinations_with_replacement
import math,sys,io,hashlib,csv
from pathlib import Path
import pymupdf
from scipy.stats import t as student
import requests
def panels(pic='printed.png',threshold=128,box=6,rule='round'):
 v=np.array(Image.open(pic).convert('L'))<threshold
 sx=v.shape[1]/981;sy=v.shape[0]/1014
 b=round(box*sx)
 for pan,x0,x1,y0,y1 in [('A',111,436,396,77),('B',620,941.5,396,100),('C',110,436,908,590),('D',620,943,908,613)]:
    a=v.copy()
    a[:round((52 if pan in 'AB' else 567)*sy),:]=False;a[round((y0-3)*sy):,:]=False
    a[:,:round((x0+4)*sx)]=False;a[:,round((x1+19)*sx):]=False
    l,n=label(binary_opening(a,np.ones((b,b),bool)))
    h=Counter();vsum=Counter();vsq=Counter();surv=np.zeros((10,40))
    for j,(Y,X) in enumerate(find_objects(l),1):
        w=X.stop-X.start; ht=Y.stop-Y.start
        if w<8*sx or ht<8*sy:continue
        ix=round(((X.stop+X.start-1)/2/sx-x0)*10/(x1-x0)+4)
        reps=1+(max(w/sx,ht/sy)>16)

        if rule=="single":reps=1
        cy=(Y.start+Y.stop-1)/2/sy
        if reps==2 and rule in ('down','up'):
            cy+=(1 if rule=='down' else -1)*max(0,(ht/sy-13)/2)
        y=40+(y0-cy)*(12 if pan in 'AC' else 30)/(y0-y1)
        if rule!='continuous':y=round(y)
        h[ix]+=reps
        surv[ix-5]+=reps*(np.arange(40,80)<y)
        vsum[ix]+=reps*y
        vsq[ix]+=reps*y*y
    yield pan,np.array([[h[j],vsum[j],vsq[j]] for j in range(5,15)],dtype=float).T,surv

def calc(x):
 n,s,q=x
 levels=np.arange(5,15)
 total=n.sum()
 vx=n @ levels**2-(n @ levels)**2/total
 vy=q.sum()-s.sum()**2/total
 return (s @ levels-s.sum()*(n @ levels)/total)/np.sqrt(vx*vy)
def conditional(x,y,edges=()):
 n,s,q=x
 m,t,u=y
 assert np.all(n==m)
 nn=n.sum()
 sxx=q.sum()-s.sum()**2/nn;syy=u.sum()-t.sum()**2/nn
 denominator=np.sqrt(sxx*syy)
 levels=np.arange(5,15)
 h=np.digitize(levels,edges)
 # Bounds from sums alone with Cauchy inside groups.
 center=-s.sum()*t.sum()/nn
 rad=0.
 for j in sorted(set(h)):
    z=h==j
    count=n[z].sum()
    if count<=0:continue
    center+=s[z].sum()*t[z].sum()/count
    rad+=np.sqrt(max(0,q[z].sum()-s[z].sum()**2/count)*max(0,u[z].sum()-t[z].sum()**2/count))
 # Combine with separate linear projections onto score and coarse groups.
 a=np.column_stack([np.ones_like(n),levels]+[(h==i).astype(float) for i in sorted(set(h))[1:]])
 b=np.linalg.pinv(a.T @ (n[:,None]*a))
 p=a @ b @ a.T
 center2=s @ p @ t-s.sum()*t.sum()/nn
 r2=np.sqrt(max(0,q.sum()-s @ p @ s)*max(0,u.sum()-t @ p @ t))
 return np.array([center-rad,center+rad,center2-r2,center2+r2])/denominator

def bound(a,b,f,g,edges):
    assert np.all(a[0]==b[0])
    levels=np.arange(5,15)
    h=np.digitize(levels,edges)
    n=a[0].sum()
    vx=a[2].sum()-a[1].sum()**2/n
    vy=b[2].sum()-b[1].sum()**2/n
    low=hi=-f.sum()*g.sum()/n
    for j in sorted(set(h)):
        z=h==j;cnt=a[0,z].sum()
        if cnt<=0:continue
        p=f[z].sum(0)[:,None]
        q=g[z].sum(0)[None,:]
        low+=np.maximum(0,p+q-cnt).sum()
        hi+=np.minimum(p,q).sum()
    return np.array([low,hi])/np.sqrt(vx*vy)

def alternatives(x,surv,n,r,tol=.0005):
    """Treat each occupied bin as one mark. Distribute missing mass over all occupied bins."""
    weights=np.column_stack([x[0]-surv[:,0],surv[:,:-1]-surv[:,1:]])
    assert np.all(weights>=0) and weights.sum()==x[0].sum()
    support=np.argwhere(weights>0)
    k=int(n-x[0].sum())
    assert 0<=k<=4
    passed=[];total=0
    for choice in combinations_with_replacement(range(len(support)),k):
        total+=1
        q=x.copy()
        for j in choice:
            level,val=support[j];v=40+val
            q[:,level]+=[1,v,v*v]
        if abs(calc(q)-r)<=tol:
            h=surv.copy()
            for j in choice:
                level,val=support[j]
                h[level,:val]+=1
            passed.append((q,h))
    return total,passed

def matched(pairs,name,tol):
    target={'muscle':('A','B',17,.764,.344),'skin':('C','D',10,.715,.134)}
    l,r,n,x,y=target[name]
    n1,a=alternatives(*pairs[l],n,x,tol)
    n2,b=alternatives(*pairs[r],n,y,tol)
    joint=[(f,g) for f in a for g in b if np.all(f[0][0]==g[0][0])]
    return dict(tissue=name,tolerance=tol,x_possible=n1,y_possible=n2,x_pass=len(a),y_pass=len(b),both=len(joint)),joint

def coarse(a,b,f,g,min_n):
    # Intersect all valid limits. Repeated cut points at unobserved scores can give the same bound.
    lv=np.arange(5,15)
    seen=set();boxes=[]
    for j in range(10):
        for edges in combinations(range(6,15),j):
            grp=np.digitize(lv,edges)
            ns=tuple(int(a[0,grp==k].sum()) for k in range(j+1))
            if min(ns)<min_n or ns in seen:continue
            seen.add(ns)
            B=bound(a,b,f,g,edges)
            boxes.append(B)
    x=np.array(boxes)
    return len(seen),np.array([x[:,0].max(),x[:,1].min()])

def limits(a,b,f,g,eps=1):
    """Bound partial age correlation, with CAG and score treated as fixed integers."""
    n=b[0].sum()
    assert np.all(a[0]==b[0])
    p,q=calc(a),calc(b)
    assert p>abs(q)
    M=p*q+np.array([-1,1])*np.sqrt((1-p*p)*(1-q*q))
    cauchy=conditional(a,b,range(6,15))[:2]
    dist=bound(a,b,f,g,range(6,15))
    num,c=coarse(a,b,f,g,3)
    assert c[0]<=dist[0]+1e-8 and c[1]+1e-8>=dist[1]
    assert cauchy[0]<=dist[0]+1e-8 and cauchy[1]+1e-8>=dist[1]
    full=[]
    for method,r in [('PSD',M),('Cauchy',cauchy),('thresholds',dist),('coarse3',c)]:
        u=np.array([max(r[0],M[0]),min(r[1],M[1])])
        assert u[0]<=u[1]+1e-8
        # Partial correlation is decreasing for these positive p>q.
        partial=(q-p*u)/np.sqrt((1-p*p)*(1-u*u))
        sst=b[2].sum()-b[1].sum()**2/n
        def radius(d):
            ratio=d*np.sqrt(n/(sst*(1-max(u*u))))
            return 2*np.sin(np.arcsin(min(1.,ratio))/2) if ratio<1 else 2.
        worst=min(1,abs(partial).max()+radius(eps))
        P=0 if worst>=1 else 2*student.sf(worst*math.sqrt((n-3)/(1-worst**2)),n-3)
        full.append(dict(method=method,partitions=num if method=='coarse3' else None,
                 min_corr=u[0],max_corr=u[1],min_adjusted=partial[1],max_adjusted=partial[0],
                 age_perturbation_yr=eps,max_abs_after_perturbation=worst,min_nominal_P=P))
    return full

def load_images(cache):
    # Only the original editions used in this check.
    info=[('figure.jpg','https://cdn.ncbi.nlm.nih.gov/pmc/blobs/e9d7/1288267/d5f9ad21feeb/AJHGv65p966fg4.jpg','497a7ac3d33d57279ef09cd8e61ad4e892a11075bd306ac58fe5929a56711462'),
          ('japan.pdf','https://europepmc.org/articles/PMC1288267?pdf=render','c3f283dcdfa1f4e6053929f5477e51dddba36933100c08e079d0df911b384154')]
    for nm,url,h in info:
        out=cache/nm
        if not out.exists():
            response=requests.get(url,timeout=150);response.raise_for_status();buf=response.content
            assert hashlib.sha256(buf).hexdigest()==h
            out.write_bytes(buf)
        assert hashlib.sha256(out.read_bytes()).hexdigest()==h
    with pymupdf.open(cache/'japan.pdf') as doc:
        image=doc.extract_image(31)
    assert (image['width'],image['height'])==(981,1014)
    return {'pdf':io.BytesIO(image['image']),'pmc':cache/'figure.jpg'}

def run(cache,dest):
    for p in (cache,dest):
        assert p!=Path(__file__).resolve().parent
        p.mkdir(exist_ok=True,parents=True)
    trials=[];mult=[];interval=[];base={}
    for edition,pic in load_images(cache).items():
        for th in (96,128,160):
            for w in (5,6,7):
                for rule in (['round','continuous','up','down'] if (th,w)==(128,6) else ['round']):
                    z={k:(x,y) for k,x,y in panels(pic,th,w,rule)}
                    n=[int(x[0].sum()) for x,_ in z.values()]
                    freq=lambda k:z[k][0][0]
                    trials.append(dict(edition=edition,threshold=th,kernel=w,rule=rule,
                        correct_totals=int(n==[17,17,10,10]),
                        muscle_same=int(np.all(freq('A')==freq('B'))),skin_same=int(np.all(freq('C')==freq('D'))),
                        **{k+'_r':calc(x) for k,(x,y) in z.items()}))
                    if (th,w,rule)==(128,6,'round'):base[edition]=z
        pairs={k:(x,y) for k,x,y in panels(pic,rule='single')}
        for name in ['muscle','skin']:
            for tol in [.0005,.002,.005,.01]:
                stats,valid=matched(pairs,name,tol)
                mult.append(dict(edition=edition,**stats))
                if tol==.0005:
                    print(edition,stats)
                if not valid:continue
                # Union of permissible intervals. Each marginal set remains unlinked.
                rows={}
                for (a,f),(b,g) in valid:
                    for d in [0,.5,1,2]:
                        for record in limits(a,b,f,g,d):
                            key=(d,record['method'])
                            rows.setdefault(key,[]).append(record)
                for (d,method),tab in rows.items():
                    s={k:(min if k.startswith('min_') else max)(t[k] for t in tab)
                       for k in tab[0] if k.startswith(('min_','max_'))}
                    interval.append(dict(edition=edition,tissue=name,tolerance=tol,method=method,age_error=d,**s))
    for k in base['pdf']:
        assert np.array_equal(base['pdf'][k][0],base['pmc'][k][0])
    for nm,tab in [('render',trials),('multiplicity',mult),('bounds',interval)]:
        with (dest/('g19_'+nm+'.csv')).open('w') as f:
            writer=csv.DictWriter(f,fieldnames=list(tab[0]),lineterminator='\n')
            writer.writeheader()
            for row in tab:writer.writerow({k:format(v,'.10g') if isinstance(v,float) else v for k,v in row.items()})
if __name__=='__main__':run(*(Path(x).resolve() for x in sys.argv[1:]))
