"""G06. Original audit of one class probability. No individual, sequence or genotype inputs.
No network calls. Optionally compile an isolated, hash-pinned source function supplied by
the reader. The optional path must be a local GangSTR v2.5 checkout.
"""
from math import exp, pi, erf, sqrt, log
from pathlib import Path
import argparse, subprocess, tempfile, hashlib, csv

F=3000
R=75
M=3
def normal(mu,sd):
    def pdf(x):
        return exp(-0.5*((x-mu)/sd)**2)/(sqrt(2*pi)*sd)
    def cdf(x):
        return (1+erf((x-mu)/(sqrt(2)*sd)))/2
    return pdf,cdf

def probability(k,mu,sd,mode='square',r=R):
    """Mousavi supplement p4. Substitute a single coefficient for mode xor.
    mode integral enforces the lower support from p3 on the short side as well."""
    assert isinstance(sd,int) and sd>2
    L=k*M
    if L<r:return 0.
    a,b=2*r,2*F+L
    f,G=normal(mu,sd)
    div=(G(b)-G(a))*(b-a)
    if L<a:
        return (L-r)*(G(b)-G(a if mode=='integral' else L))/div
    c=sd^2 if mode=='xor' else sd**2
    return ((mu-r)*(G(L)-G(a))-c*(f(L)-f(a))+(L-r)*(G(b)-G(L)))/div

def quadrature(k,mu,sd,r=R):
    """Integrate (min(x,L)-r) directly against the truncated fragment distribution.
    Integrate by subintervals in z, to avoid overlooking a narrow density peak."""
    from scipy.integrate import quad
    L=k*M
    lower,upper=2*r,2*F+L
    if L<r:return 0
    z1=(lower-mu)/sd
    z2=(upper-mu)/sd
    f=lambda z:exp(-z*z/2)/sqrt(2*pi)
    points=[z for z in [-12,-6,0,6,12,(L-mu)/sd] if z1<z<z2]
    mass=quad(f,z1,z2,points=points,epsabs=1e-12,epsrel=1e-12)[0]
    val=quad(lambda z:f(z)*(min(mu+sd*z,L)-r),z1,z2,
             points=points,epsabs=1e-12,epsrel=1e-12)[0]
    return val/((upper-lower)*mass)

def audit_cpp(repo,rows):
    """Compile only the reviewed, pinned class method, with analytic Gaussian lookups.
    This checks execution of the algebra in isolation. No BAM, optimizer or caller run."""
    def load(name,expected):
        x=(repo/'src'/name).read_bytes()
        if hashlib.sha256(x).hexdigest()!=expected:raise ValueError('File does not match inspected v2.5: '+name)
        return x.decode()
    f=load('frr_class.cpp','7770751caa9f15ea09b7fc5a711ed8809daf83b045936db04b7d9036aa167ab4')
    h=load('read_class.h','c2674b7ec5006994291272678064f3a6529364d312bc5e76ffe41feb0e83af9c')
    assert 'int32_t dist_sdev;' in h
    method=f[f.index('bool FRRClass::GetLogClassProb('):f.index('bool FRRClass::GetLogReadProb(')]
    # Only integer arguments within the density table or its far upper tail occur here.
    # For the supplied modes, top > 2,000. The source returns CDF 1 and PDF 0 there.
    mock=r"""
#include <cstdint>
#include <cmath>
#include <iostream>
#include <iomanip>
using namespace std;
class FRRClass {
public:
 int32_t dist_mean, dist_sdev, flank_len=3000;
 double NEG_INF=-INFINITY;
 double InsertSizeCDF(int32_t x) {
   if (x>=2000) return 1;
   return 0.5*erfc((dist_mean-x)/(sqrt(2.)*dist_sdev));
 }
 double InsertSizePDF(int32_t x) {
   if (x>=2000) return 0;
   double z=double(x-dist_mean)/dist_sdev;
   return exp(-0.5*z*z)/(dist_sdev*sqrt(2.*acos(-1.)));
 }
 bool GetLogClassProb(const int32_t&,const int32_t&,const int32_t&,double*);
};
"""
    driver=r"""
int main() {
 FRRClass a;
 int32_t k,r;
 while(cin>>k>>a.dist_mean>>a.dist_sdev>>r) {
   double val=0;
   if (!a.GetLogClassProb(k,r,3,&val)) return 2;
   cout<<setprecision(17)<<exp(val)<<endl;
 }
}
"""
    with tempfile.TemporaryDirectory() as d:
        src=Path(d)/'check.cc'
        src.write_text(mock+method+driver)
        out=Path(d)/'check'
        subprocess.run(['g++','-std=c++17','-O2',str(src),'-o',str(out)],check=True)
        inp=''.join('%d %d %d %d\n'%(i['repeat'],i['mu'],i['sd'],i['r']) for i in rows)
        raw=subprocess.run([str(out)],input=inp,text=True,capture_output=True,check=True).stdout
    got=[float(v) for v in raw.splitlines()]
    assert len(got)==len(rows)
    err=max(abs(x-i['as_coded']) for x,i in zip(got,rows))
    print('Isolated tagged method max absolute difference',err,'over',len(rows))
    assert err<1e-12

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('out',type=Path)
    ap.add_argument('--source',type=Path)
    a=ap.parse_args()
    a.out.mkdir(exist_ok=True,parents=True)
    report=[]
    full=[]
    for r in [75,100,150]:
        for mu in [150,175,200,225,250,300,350,400]:
            if 2*r>mu:continue
            for sd in [20,30,40,50,60,80]:
                ratios=[]
                for k in range(26,121):
                    if k*M<=r:continue
                    x=probability(k,mu,sd,'xor',r)
                    q=probability(k,mu,sd,'square',r)
                    t=probability(k,mu,sd,'integral',r)
                    assert x>0 and q>0 and t>0
                    if k*M<=2*r:assert x==q
                    ratios.append((x/q,k))
                    full.append(dict(r=r,mu=mu,sd=sd,repeat=k,as_coded=x,printed=q,
                                     consistent_support=t,ratio=x/q))
                local=[(v,k) for v,k in ratios if 55<=k<=70]
                report.append(dict(read_length=r,mean=mu,sd=sd,
                   peak_ratio_55_70=max(local)[0],peak_length_55_70=max(local)[1],
                   min_ratio=min(ratios)[0],min_length=min(ratios)[1],
                   max_ratio=max(ratios)[0],max_length=max(ratios)[1]))
    if a.source:audit_cpp(a.source,full)
    # The independent integral check covers boundary, interior, short and long controls.
    errors=[]
    for row in full:
        if row['repeat'] in [38,49,50,51,55,60,64,68,75,83,84,100,101,120]:
            y=quadrature(row['repeat'],row['mu'],row['sd'],row['r'])
            errors.append(abs(y-row['consistent_support']))
    print('Quadrature max abs error',max(errors),'over',len(errors))
    assert max(errors)<1e-12
    primary=[x for x in full if (x['r'],x['mu'],x['sd'])==(75,200,40)]
    for x in primary:
        if x['repeat'] in (38,49,50,51,55,60,65,66,67,68,70,83,84,100):
            print(x['repeat'],round(x['ratio'],7),round(x['printed']/x['consistent_support'],7))
    for name,series in [('primary_curve',primary),('insert_sensitivity',report)]:
        with (a.out/(name+'.csv')).open('w',newline='') as file:
            w=csv.DictWriter(file,fieldnames=list(series[0]),lineterminator='\n')
            w.writeheader()
            for row in series:w.writerow({k:'%.10g'%v if type(v)==float else v for k,v in row.items()})
if __name__=='__main__':main()
