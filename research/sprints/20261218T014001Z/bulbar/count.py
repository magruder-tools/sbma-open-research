#!/usr/bin/env python3
"""W13 | Partial rank bounds in a 20-person SBMA study.
Python 3.10+, stdlib. Reads published correlations directly from the
public supplementary file (in memory) or from a local copy supplied
as the first argument. Prints derived group-level summaries only.
"""
from hashlib import sha256
from io import BytesIO
from itertools import combinations
from math import comb, sqrt
from sys import argv
from urllib.request import urlopen
from xml.etree import ElementTree
from zipfile import ZipFile

SOURCE='https://pmc-oa-opendata.s3.amazonaws.com/PMC5553229.1/ACN3-4-534-s001.docx'
HASH='41da704ba807747e257013ce460ddf8f774aee1da00fbbf78191a822185417e6'
ERROR=.0005
NAMES=('ALS total','ALS bulbar','SBMA total','SBMA bulbar','SWAL','SDQ','oral','pharyngeal')
LABELS=('3 mL','3 mL x3 mean','10 mL')

def read_s7():
    if len(argv)>1:
        with open(argv[1],'rb') as f:
            data=f.read()
    else:
        try:
            data=urlopen(SOURCE,timeout=40).read()
        except OSError:
            data=urlopen(SOURCE+'?md5=ed3f191d744ea12c558d2d87dcf93daa',timeout=40).read()
    if sha256(data).hexdigest()!=HASH:
        raise ValueError('Source version changed. Verify tables before rerunning.')
    with ZipFile(BytesIO(data)) as z:
        root=ElementTree.fromstring(z.read('word/document.xml'))
    w='{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'
    tables=root.findall('.//'+w+'tbl')
    assert len(tables)>=9
    challenge=[[] for _ in range(3)]
    pairs=[]
    for tab in tables[6:9]:
        rows=tab.findall(w+'tr')
        assert len(rows)==9
        vals=[[],[],[]]
        for row in rows[1:]:
            cells=[''.join(t.text or '' for t in cell.iter(w+'t')).strip()
                   for cell in row.findall(w+'tc')]
            assert len(cells)==4
            for j,cell in enumerate(cells[1:]):
                r=float(cell.strip()[:6] if cell.startswith('-') else cell.strip()[:5])
                p=float(cell.split('(')[1].split(')')[0])
                vals[j].append(r)
                pairs.append((r,p))
        for result,col in zip(challenge,vals):
            result.append(col)
    assert len(pairs)==72
    # Ordinary t approximation for a Spearman test, n=20.
    # Under Pearson's null, density proportional to (1-r^2)^8.
    integral=lambda x:sum((-1)**j*comb(8,j)*x**(2*j+1)/(2*j+1) for j in range(9))
    err=max(abs(p-(1-integral(abs(r))/integral(1))) for r,p in pairs)
    print('n20 t-approx max printed p mismatch',round(err,6),
          'smallest reported p',min(p for r,p in pairs))
    assert err<.002
    assert challenge[2][2][4:]==[-.426,.318,.421,.320]
    return challenge

def one(a,b,eps=ERROR):
    # Min |partial correlation| of count and outcome after one covariate.
    u=max(abs(a)-eps,0)
    v=abs(b)+eps
    return sqrt(max(0,(u*u-v*v)/(1-v*v)))

def approx_span(f,s,c):
    # Minimum sup norm residual over all linear combinations of the
    # two columns. Check normalized null vectors on triples of rows.
    # This is a printed-center check, not a rounding certificate.
    best=0.
    for i,j,k in combinations(range(len(c)),3):
        z1=f[j]*s[k]-s[j]*f[k]
        z2=f[k]*s[i]-s[k]*f[i]
        z3=f[i]*s[j]-s[i]*f[j]
        d=abs(z1)+abs(z2)+abs(z3)
        if d:
            best=max(best,abs(z1*c[i]+z2*c[j]+z3*c[k])/d)
    return best

def two_outcomes(a,b,c,d,interval=(-1,1),eps=ERROR,steps=20000):
    # C vs O controlling both F and P. Known correlations
    # a=CO b=CP c=FO d=FP, all positive here. Unknown x=CF and y=OP.
    # First remove F. Then apply the one-covariate bound with P.
    # Intervals cover every x (including endpoints by continuity).
    assert min(a,b,c,d)>eps
    lo,hi=interval
    h=(hi-lo)/(2*steps)
    best=1.
    for j in range(steps):
        x=lo+(2*j+1)*h
        def bounds(alpha,gamma):
            err=eps*(1+abs(x))+(gamma+eps)*h+1e-13
            u=abs(alpha-gamma*x)
            return max(0,u-err)**2/(1-(gamma-eps)**2),(u+err)**2/(1-(gamma+eps)**2)
        # A=(a-cx)^2/(1-c^2), B=(b-dx)^2/(1-d^2).
        amin,amax=bounds(a,c)
        bmin,bmax=bounds(b,d)
        wmax=1-max(abs(x)-h,0)**2+1e-13
        if wmax<max(amin,bmin):
            continue
        # Partial CO after F alone must be positive to claim a sign.
        if a-c*x<=eps*(1+abs(x))+(c+eps)*h+1e-13:
            return 0.
        # Lower bound for (A-B)/(1-x^2-B), allowing wider intervals.
        if amin<=bmax:
            return 0.
        best=min(best,(amin-bmax)/(wmax-bmin))
    return sqrt(best)

def joint_residues(f,s,c,krange=(-1,1),eps=ERROR):
    # At least one of ALSFRS-R bulbar and SWAL-QOL symptoms must
    # retain an absolute partial rank correlation with C after F and S.
    # Test signed mixtures of the two outcome vectors. A finite set of
    # weights suffices for a lower bound. All k=corr(F,S) are covered.
    # Use 0.0002 wide intervals.
    l,r=krange
    vec=[(f[j],s[j],c[j]) for j in (1,4)]
    weights=[(i/100,1-abs(i)/100) for i in range(-100,101)]
    pairs=[]
    for a,b in weights:
        p,q,t=(a*u+b*v for u,v in zip(*vec))
        pairs.append((abs(a),abs(b),max(0,abs(t)-eps)**2,
                      (abs(p+q)+2*eps)**2/2,(abs(p-q)+2*eps)**2/2))
    best=1.
    steps=round((r-l)*5000)
    for j in range(steps):
        low=l+(r-l)*j/steps
        hi=l+(r-l)*(j+1)/steps
        # Upper norm of outcome residual after both F and S.
        residual=[]
        for p,q,t in vec:
            qmin=(max(0,abs(p+q)-2*eps)**2/(2*(1+hi))
                 +max(0,abs(p-q)-2*eps)**2/(2*(1-low)))
            if qmin>1+1e-13:
                break
            residual.append(sqrt(max(0,1-qmin+1e-13)))
        if len(residual)<2:
            continue
        if low<=-1 or hi>=1:
            return 0.
        bound=0.
        # For each mixture, square norm of its projection into F,S is
        # convex as a function of k, so use the larger endpoint value.
        for a,b,t2,plus,minus in pairs:
            pr=max(plus/(1+low)+minus/(1-low),plus/(1+hi)+minus/(1-hi))
            gap=t2-pr-1e-13
            if gap>0:
                bound=max(bound,sqrt(gap)/(a*residual[0]+b*residual[1]))
        best=min(best,bound)
    return best

def reverse_example(x,y,a=.421,b=.320,c=.297,d=.388):
    # PSD witness for selected four correlations, no fitted observations.
    # Eliminate C,O. Schur complement of their correlation matrix.
    u=1-(x*x+c*c-2*a*x*c)/(1-a*a)
    v=1-(b*b+y*y-2*a*b*y)/(1-a*a)
    w=d-(x*b+c*y-a*(x*y+b*c))/(1-a*a)
    assert u>0 and v>0 and u*v>w*w
    return w/sqrt(u*v)

def main():
    tab=read_s7()
    for label,(f,s,c) in zip(LABELS,tab):
        print(label,'minimax raw residual on 8 scales',round(approx_span(f,s,c),6))
        for j in (1,3,4,5,6,7):
            print(' ',NAMES[j],'count partial abs lower after F, S separately',
                  round(one(c[j],f[j]),6),round(one(c[j],s[j]),6))
        print(' count vs oral after F and P, or S and P',
              *(round(two_outcomes(c[6],c[7],v[6],v[7]),6) for v in (f,s)))
    f,s,c=tab[2]
    print('10mL max abs partial lower, ALS bulbar or SWAL after F and S',
          round(joint_residues(f,s,c),6))
    print(' conditional on 0<=corr(F,S)<=.70',
          round(joint_residues(f,s,c,(0,.70)),6))
    a,b,cc,d=c[6],c[7],f[6],f[7]
    print('10mL count vs oral after F and P, print centers',
          round(two_outcomes(a,b,cc,d,eps=0),6))
    print('10mL first vs pharyngeal after C and O with 0<=corr(C,F)<=.85',
          round(two_outcomes(d,cc,b,a,(0,.85)),6))
    print('10mL PSD witness, first vs pharyngeal after C,O if CF=-.70 OP=.99',
          round(reverse_example(-.70,.99),6))
    print('SDQ raw components correlation if additive',
          *(round((t*t-o*o-p*p)/(2*o*p),5) for t,o,p in
            [(7.7,3.,5.2),(7.65,3.05,5.25),(7.75,2.95,5.15)]))
    print('count vs oral after F,P, extra coefficient perturbation',
          [(e,round(two_outcomes(a,b,cc,d,eps=e),6)) for e in (.001,.005,.01,.02,.05)])
if __name__=='__main__':
    main()
