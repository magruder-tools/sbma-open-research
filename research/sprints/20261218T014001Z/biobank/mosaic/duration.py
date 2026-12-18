"""Optional companion to check.py. Verify a timing counterexample using covariance matrices only."""
from pathlib import Path
from argparse import ArgumentParser
from itertools import product
from math import sqrt
from check import LINES, P_XM, ROUND, UK, fmt, invert, partial, tail, thresholds

HERE = Path(__file__).resolve().parent


def corr(n, i=0., j=0.):
    return tuple(-invert(p+h,n-2) for p,h in zip(UK["onset"],(i,j)))


def threshold_table():
    rows=[["N","u_floor_for_eta_nonnegative","u_ceiling_for_negative_P05",
           "min_P_negative_with_eta_nonnegative","min_P_rounding_low","min_P_rounding_high"]]
    for n in range(4,40):
        b,c=corr(n)
        ustar=thresholds(-b,-c,n)[1]
        p=tail(partial(c,b,b*c),n-3)
        margins=[]
        for i,j in product((-ROUND,ROUND),repeat=2):
            x,y=corr(n,i,j)
            r=abs(y)*sqrt((1-x*x)/(1-x*x*y*y))
            margins.append(tail(r,n-3))
        assert (p<.05)==(ustar>b*c)
        assert (n>=27)==(min(margins)<.05)==(max(margins)<.05)
        assert min(margins)>.025
        rows.append([n,b*c,ustar,p,min(margins),max(margins)])
    return rows


def identities():
    # Each tuple is a vector of coefficients of four orthogonal factors.
    # There is no simulation and no data for any individual.
    def dot(v,w):
        return sum(a*b for a,b in zip(v,w))

    def cov(vectors):
        return tuple(tuple(dot(v,w) for v in vectors) for w in vectors)

    def same(matrix,reference):
        assert max(abs(x-y) for a,b in zip(matrix,reference) for x,y in zip(a,b))<1e-11

    selected=next(z for z in LINES if z["source"]=="pdf" and z["method"]=="peak" and z["trim"]=="0.10")
    A,B,C,A0,B0,C0=(float(selected[t]) for t in ("A_MX","B_YX","C_YM","A0","B0","C0"))
    m,n,x=37,32,.40
    a=invert(P_XM,m-2)
    b,c=corr(n)
    sy=B/b
    sm=sy*c/C
    sx=1.
    syx=sy*sqrt(1-b*b)
    X=(sx,0.,0.,0.)
    xbar=(C*A0+C0-B0)/(B-C*A)
    mbar=A*xbar+A0
    ybar=B*xbar+B0
    assert abs(ybar-(C*mbar+C0))<1e-10
    rows=[["m","n","x","u","kappa","adjusted_r","nominal_P","eta","d_per_year","gamma",
           "residual_var_MI","det_residual_XM","min_duration_years_if_mean_draw_age_60"]]
    for u in (.19,.50):
        residual=(1-x)*((A/a)**2-x*sm**2)-(A-x*sm*u)**2
        assert residual>0
        q=partial(c,b,u)
        gamma=sy/sm*(c-b*u)/(1-u*u)
        g=sm/sy*(c-b*u)/(1-b*b)
        eta=sm*(u-b*c)/(1-b*b)
        assert eta>=0 and g<0 and gamma<0 and abs(g*gamma-q*q)<1e-10
        target=((1,u*sm,B),(u*sm,sm**2,c*sm*sy),(B,c*sm*sy,sy**2))
        # Model A. A stable marker M is incorporated into the onset model.
        baseline=(sm*u,0.,sm*sqrt(1-u*u),0.)
        onset=(B,syx*sqrt(1-q*q),gamma*baseline[2],0.)
        same(cov([X,baseline,onset]),target)
        assert mbar>sum(map(abs,baseline)) and ybar>sum(map(abs,onset))
        # Model B. The marker changes with duration after onset.
        Y=(B,syx,0.,0.)
        for kappa in (0.,.5):
            d=g/(kappa-1)
            T=(kappa*B,kappa*syx,syx,0.)
            duration=tuple(t-y for t,y in zip(T,Y))
            var=sm**2*(1-u*u)*(1-q*q)-d*d*syx**2
            assert var>0
            M=tuple(eta*xx+d*dur+err for xx,dur,err in zip(X,duration,(0.,0.,0.,sqrt(var))))
            same(cov([X,M,Y]),target)
            # For bounded factors of magnitude <=1, any marker and duration
            # with these means is positive in the algebraic illustration.
            dmin=60-ybar-sum(map(abs,duration))
            assert dmin>0 and mbar>sum(map(abs,M))
            rows.append([m,n,x,u,kappa,q,tail(q,n-3),eta,d,gamma,var,residual,dmin])
    return rows


if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true")
    write=parser.parse_args().write
    for name,calc in (("duration",identities),("duration_limits",threshold_table)):
        rows=calc()
        assert all(len(r)==len(rows[0]) for r in rows)
        text="\n".join("\t".join(map(fmt,row)) for row in rows)+"\n"
        file=HERE/(name+".tsv")
        if write:
            file.write_text(text)
        else:
            assert text==file.read_text()
        print(name,len(rows)-1)
