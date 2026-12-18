"""R08. Could one hypothetical common confounder erase the NIH signal?
Necessary conditions from published aggregate scatter. No individual output.
"""
import sys,itertools,csv,hashlib
from pathlib import Path
from math import sqrt,asin,acos,cos,pi
import numpy as np
from scipy.stats import t
sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'association'))
from imaging import marks,read_pdf,FILENAMES,units
A=.803445


def angle(z,delta):
    n=len(z)
    radius=[sqrt(n)*delta/np.linalg.norm(x-x.mean()) for x in z.T]
    change=sum(asin(min(1,v)) for v in radius)
    rho=np.corrcoef(z.T)[0,1]
    return cos(max(0.,acos(abs(rho))-change))


def growth(col,m,box,err,full_sd=None):
    # col in percentage points. err includes the marker and both axis endpoints.
    # Centering m extra bounded values with n existing values.
    if not m:return 0.
    n=len(col)
    norm=max(0.,np.linalg.norm(col-col.mean())-sqrt(n)*err)
    low=norm*norm
    if box is None:return 1.
    l,h=box
    extra=0.
    for offset in [-err,err]:
        u=l-col.mean()-offset
        v=h-col.mean()-offset
        for j in range(m+1):
            extra=max(extra,j*u*u+(m-j)*v*v-(j*u+(m-j)*v)**2/(n+m))
    ans=extra/(low+extra)
    if full_sd is not None:
        ans=min(ans,1-low/((n+m-1)*full_sd**2))
        if ans<0:return None
    return ans


def maximize(r,x2,y2):
    # Upper envelope of r cos(a) cos(b) + sin(a) sin(b) in a box.
    # For r<1 no positive maximum in the interior. Optimize the two outer edges.
    def edge(x,y):
        u=sqrt(x)
        v=r*sqrt(1-x)
        z=min(sqrt(y),u/max(1e-30,sqrt(u*u+v*v)))
        return u*z+v*sqrt(1-z*z)
    return max(r,edge(x2,y2),edge(y2,x2))


def scenario(z,m,error,axis,xlim,ylim,sd):
    assert len(z)+m==14
    q=angle(z,error)
    p=units(z,'B')
    # Marker offset error and uncertain endpoint pixels. Rescaling by any
    # positive affine map leaves the within-plot correlation unchanged.
    ex=50*(error+axis)/630
    ey=80*(error+axis)/564
    lx=growth(p[:,0],m,xlim,ex,sd)
    ly=growth(p[:,1],m,ylim,ey)
    if lx is None or ly is None:return None
    return maximize(q,lx,ly)


def summary(z,name,error,axis,xlim,ylim,sd,missing=0,duplicate=False):
    if duplicate:
        cases=[np.vstack([z,v]) for v in z]
    else:
        cases=[np.delete(z,s,axis=0) for s in itertools.combinations(range(len(z)),missing)]
    m=14-len(cases[0])
    values=[scenario(u,m,error,axis,xlim,ylim,sd) for u in cases]
    lim=[x for x in values if x is not None]
    if not lim:return
    high=min(1,max(lim)+1e-10)
    extra=max(0.,A*A-high*high)
    partial=0 if not extra else sqrt(extra/(1-high*high))
    p=2*t.sf(partial*sqrt(11/(1-partial*partial)),11)
    return dict(model=name,shared=14-m,plotted_symbols_removed=missing,hidden_duplicate=int(duplicate),
        positions=len(cases),feasible_under_screen=len(lim),pixel_radius=error,axis_radius=axis,
        liver_abs_correlation_at_most=high,extra_R2_at_least=extra,
        inverse_partial_magnitude_at_least=partial,nominal_p_upper_if_ordinary=p)


def run(path):
    assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==FILENAMES[0]
    a=read_pdf(path,5,(2261,1612))
    z,n=marks(a,'B',5,125,'erosion')
    assert n==13
    trial=[('table_range',(2.5,44.5),None,None),('also_table_sd',(2.5,44.5),None,14.5),
           ('population_sd',(2.5,44.5),None,14.5*sqrt(14/13)),
           ('table_range_thigh_0_100',(2.5,44.5),(0,100),None),
           ('both_0_100',(0,100),(0,100),None),
           ('thigh_only',None,(0,100),None),
           ('broader_liver_range',(0,66.5),None,None)]
    rows=[]
    for e,axis in [(0,0),(1,1),(2,2),(4,3)]:
        rows.append(summary(z,'extra_duplicate',e,axis,None,None,None,duplicate=True))
        for name,x,y,sd in trial:
            for missing in range(4):
                row=summary(z,name,e,axis,x,y,sd,missing)
                if row:rows.append(row)
    with open(ROOT/'bounds.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0])
        w.writeheader()
        for d in rows:
            w.writerow({k:round(float(v),10) if isinstance(v,(float,np.floating)) else v for k,v in d.items()})
            if d['pixel_radius']==2 and d['plotted_symbols_removed']<=1:
                print(d['model'],d['shared'],*[round(float(v),5) for v in list(d.values())[-4:]])


if __name__=='__main__':
    run(sys.argv[1])
