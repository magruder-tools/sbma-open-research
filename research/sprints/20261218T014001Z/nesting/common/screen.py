"""R05. Aggregate-only consistency and sensitivity bounds for an overlap scenario."""
from pathlib import Path
import sys,csv
import numpy as np
sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parents[1]/'age'))
from clinical import parts as p
# R03 confirms orientation with the anchors below and R>0.989324 through 1e-5.
K=.989324
EPS=3e-9
PAD=1e-10


def get(path):
    data,_=p.read_workbook(path)
    f,b,pairs,g,_=p.split_blocks(data)
    a,da=p.directions(p.pair_solutions(f,'items',1e-13,False),'Walking')
    h,dh=p.directions(p.pair_solutions(b,'labs',EPS,False),'Creatinine')
    v,dv=p.directions(p.pair_solutions(g.rename(columns={'Protein':'Trait','Trait':'Protein'}),
                              'joint',1e-13,False),'Creatinine')
    aa,dae=p.row_loadings(f,a,da,1e-13)
    bb,dbe=p.row_loadings(b,h,dh,EPS)
    r=b[b.Trait.eq('Creatinine')].set_index('Protein')
    atr=pairs[pairs.Protein.eq('ALT')&pairs.Trait.eq('Creatinine')].iloc[0]
    uls=np.array([h.Creatinine-dh.Creatinine,h.Creatinine+dh.Creatinine,
                  v.Creatinine-dv.Creatinine,v.Creatinine+dv.Creatinine,
                  abs(h.ALT)-dh.ALT,abs(v.ALT)+dv.ALT,abs(atr.r)+EPS])
    assert np.all(uls>0)
    rows=[]
    for name in sorted(aa.index):
        sign=np.sign(aa[name])
        rows.append((name,sign*aa[name]-dae[name],sign*bb[name]-dbe[name],
                     sign*r.loc[name,'r']+EPS,r.loc[name,'row']))
    assert len(rows)==40
    return uls,rows,float(r.loc['EDA2R','r']-EPS)


def comp(x):
    return np.sqrt(np.maximum(0.,1-np.square(x)))


def root(a,b,d):
    # Increasing function a x - d sqrt(1-x^2) reaches positive b.
    # Only used where a>=b. If impossible, mark as >1.
    q=a*a+d*d
    return np.where(a>=b,(a*b+d*np.sqrt(np.maximum(0.,q-b*b)))/np.maximum(1e-25,q),2.)


def bound(r,x):
    return np.sqrt(np.maximum(0,r*r-x*x))/comp(x) if x<r else -1.


def screen(inp,rows,r,n=16384,extra=0,keep=K):
    bl,bh,cl,ch,al,ah,ar=inp+extra*np.array([-1,1,-1,1,-1,1,1])
    # s and t are the lower and upper end of each interval of potential
    # square-root loss fractions for H. No loss is observed.
    grid=np.linspace(0,np.pi/2,n+1)
    s=np.sin(grid[:-1])
    t=np.sin(grid[1:])
    gl=np.cos(grid[1:])
    gh=np.cos(grid[:-1])
    # ALT has to change its loading. Its possible norm loss is limited by
    # its small absolute correlation with creatinine.
    min_alt=np.maximum(0,(al-gh*ah)/t-PAD)
    valid=(min_alt<=1)&(np.hypot(t,gh*ah)+PAD>=al)
    U=np.where(min_alt<=ar,1.,ar*np.minimum(1,min_alt)+comp(ar)*comp(min_alt)+PAD)
    U=np.minimum(U,1.)
    def survives(X):
        neg=(gh*ch*comp(X)-s*X+PAD>=bl)
        pos=(np.minimum(s*X+gl*cl*comp(X),s*U+gl*cl*comp(U))<=bh+PAD)
        return np.any(valid & (U+PAD>=X) & (neg|pos))
    l,h=0.,1.
    assert survives(l) and not survives(h)
    for i in range(38):
        m=.5*(l+h)
        if survives(m):l=m
        else:h=m
    aligned=h+PAD
    # For the opposite orientation we use the necessary monotonic inequalities
    # without subdividing any marker. A false rejection would require the
    # predicted lower bound to exceed its observed upper bound.
    tests=[]
    for name,ha,hb,rp,row in rows:
        ha-=extra
        hb-=extra
        rp+=extra
        if ha<=np.sqrt(1-keep) or hb<=0:continue
        p0=np.sqrt((ha*ha-1+keep)/keep)-PAD
        # On S, the marginal correlation with creatinine is >= -D.
        D=max(0.,comp(p0)*comp(cl)-p0*cl)+PAD
        def reject(X):
            # A hypothesized loss of at least X implies a universal bound
            # on the H loss and a floor for the marker's loss.
            m=1. if X<=bh else min(1.,float(root(X,bh,ch*comp(X)))+PAD)
            if m<hb-PAD:return True
            y=max(0.,float(root(max(m,hb),hb,comp(m)*p0))-PAD)
            return X*y-comp(X)*comp(y)*D>rp+PAD
        l,h=0.,1.
        if reject(h):
            for j in range(38):
                m=.5*(l+h)
                if reject(m):h=m
                else:l=m
        tests.append((min(1.,h+PAD),name,int(row)))
    tests.sort()
    worst=max(aligned,tests[0][0])
    lower=bound(r-extra,worst)
    adjusted=bound(lower,ch) if lower>ch else -1
    return dict(padding=extra,H_retention_floor=keep,subdivisions=n,
               markers_examined=len(rows),usable=len(tests),tightest_check=tests[0][1],
               aligned_limit=aligned,opposite_limit=tests[0][0],raw_lower=lower,
               adjusted_lower=adjusted),tests


def save(name,rows):
    with open(ROOT/name,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)


def main(path):
    args=get(path)
    print('lab inputs',args[0],'r floor',args[2])
    print('TPM3',next(r for r in args[1] if r[0]=='TPM3'))
    rows=[]
    for n,extra,k in [(1024,0,K),(16384,0,K),(65536,0,K),(16384,.001,.985),
                   (16384,.005,.98),(16384,.01,.97),(16384,.02,.95)]:
        out,tests=screen(*args,n=n,extra=extra,keep=k)
        print(*out.values())
        rows.append(out)
        if n==16384 and not extra:
            print('five strongest restrictions',tests[:5])
            save('controls.csv',[dict(marker=name,workbook_row=line,
                       opposite_norm_loss_limit=lim) for lim,name,line in tests])
    save('bounds.csv',rows)


if __name__=='__main__':
    main(sys.argv[1])
