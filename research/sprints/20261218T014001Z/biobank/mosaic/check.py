"""Small-sample correlation bounds. Offline, Python 3.10+ standard library.

Run from any directory. The printed P values and correlations are transcribed
from the sources identified in README.md. No individual-level inputs.
"""
from argparse import ArgumentParser
from csv import DictReader
from functools import cache
from itertools import product
from math import acos, pi, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
with (HERE/"lines.tsv").open() as fp:
    LINES = list(DictReader(fp, delimiter="\t"))

# Fratta 2014 (Neurology) Fig 4C and D, supplement e-6.
P_XM = .0014
UK = {"onset":(.0085,.0227), "weakness":(.0038,.2167), "handrail":(.0008,.0850)}
ROUND = .00005
# Tanaka 1999 Fig 4. Order is N, r(heterogeneity,CAG), r(heterogeneity,age).
JP = {"muscle":(17,.764,.344), "skin":(10,.715,.134)}


def tail(r, df):
    """Two-tailed partial-correlation t test. Integrate sin(theta)^(df-1)."""
    r = min(1., abs(r))
    power = df-1
    assert power >= 0
    a, b = (1-r, 1.) if power%2 else (acos(r), pi/2)
    h = sqrt(1-r*r)
    for k in range(power%2+2, power+1, 2):
        a = ((k-1)*a - r*h**(k-1))/k
        b *= (k-1)/k
    return max(0., a/b)


@cache
def invert(p, df):
    lo, hi = 0., 1.
    for _ in range(58):
        mid = (lo+hi)/2
        if tail(mid, df)>p:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


def partial(weak, strong, u):
    return (weak-strong*u)/sqrt((1-strong**2)*(1-u**2))


def strongest(strong, weak, n):
    """Fixed marginal outcome correlations, with a freely varying third one."""
    gain = strong**2-weak**2
    rmin = sqrt(gain/(1-weak**2))
    u0 = weak/strong
    assert abs(partial(weak,strong,u0))<1e-11
    assert abs(partial(strong,weak,u0)-rmin)<1e-10
    return gain, rmin, tail(rmin,n-3)


def thresholds(strong, weak, n, alpha=.05):
    """Predictor correlation u giving the weak partial +/- critical or zero.

    Use positive magnitudes when both outcome correlations have the same sign.
    The lower root corresponds to the original direction of association.
    """
    span = sqrt((1-strong**2)*(1-weak**2))
    lo, hi = strong*weak-span, strong*weak+span
    k = invert(alpha,n-3)**2*(1-strong**2)
    d = sqrt(k*(strong**2-weak**2+k))
    a, b = (strong*weak-d)/(strong**2+k), (strong*weak+d)/(strong**2+k)
    assert lo<a<weak/strong<b<hi
    for q in (a,b):
        assert abs(tail(partial(weak,strong,q),n-3)-alpha)<1e-8
    return lo,a,weak/strong,b,hi


def uk_rows():
    rows = [["endpoint","N","abs_r_YX","abs_r_YM","min_gain_R2_X","min_abs_partial_X",
             "max_P_X","u_min","u_MI_original_P05","u_MI_zero","u_MI_reversed_P05","u_max"]]
    for endpoint,(px,pm) in UK.items():
        for n in range(4,40):
            b,c = invert(px,n-2),invert(pm,n-2)
            rows.append([endpoint,n,b,c,*strongest(b,c,n),*thresholds(b,c,n)])
    return rows


def stress():
    rows = [["endpoint","n_low","n_high","P_X_factor","P_M_factor","gain_R2_floor",
             "abs_partial_X_floor","P_X_ceiling","u_original_P05_low","u_original_P05_high",
             "u_MI_zero_low","u_MI_zero_high","u_reversed_P05_low","u_reversed_P05_high"]]
    for label,(p,q) in UK.items():
        for lo,hi,s,t in [(4,4,1,1),(5,39,1,1),(15,39,1,1),(30,39,1,1),
                          (5,39,2,2),(10,39,2,2),(15,39,2,1),(15,39,1,2)]:
            agg = []
            for n,i,j in product(range(lo,hi+1),(-ROUND,ROUND),(-ROUND,ROUND)):
                b,c = invert((p+i)*s,n-2),invert((q+j)*t,n-2)
                # The original-sign root increases with c. Its only possible
                # turning point in b has u=bc. Check that it is outside the bin.
                k = invert(.05,n-3)
                if c>k:
                    turn = sqrt((c*c-k*k)/(c*c*(1-k*k)))
                    assert not invert((p+ROUND)*s,n-2)<turn<invert((p-ROUND)*s,n-2)
                agg.append((*strongest(b,c,n),*thresholds(b,c,n)[1:4]))
            g,r,z,crit,null,rev = zip(*agg)
            rows.append([label,lo,hi,s,t,min(g),min(r),max(z),min(crit),max(crit),
                         min(null),max(null),min(rev),max(rev)])
    return rows


def max_x(t2,d,u):
    # After rescaling the M axis by k, require
    # (1-x)(t²-x) - (d-xu)² >= 0. The first zero limits x.
    assert 0<d*d<t2<1 and 0<u<d
    l = 1+t2-2*d*u
    root = (l-sqrt(l*l-4*(1-u*u)*(t2-d*d)))/(2*(1-u*u))
    assert 0<root<t2 and abs((1-root)*(t2-root)-(d-root*u)**2)<1e-12
    return root


def line_checks():
    rows = [["metric","lower_or_value","upper_if_range"]]
    main = [row for row in LINES if row["A_MX"]]
    G = [float(row["AC_over_B"]) for row in main]
    rows.append(["fitted_G",min(G),max(G)])
    for multipliers in product((1,2),repeat=3):
        s,t,v = multipliers
        required = []
        for n,i,j,h in product(range(3,40),(-ROUND,ROUND),(-ROUND,ROUND),(-ROUND,ROUND)):
            a = invert((P_XM+i)*s,n-2)
            b = invert((UK["onset"][0]+j)*t,n-2)
            c = invert((UK["onset"][1]+h)*v,n-2)
            required.append(a*c/b)
        code = "".join(str(x) for x in multipliers)
        rows.append(["required_G_"+code,min(required),max(required)])
        if code=="111":
            gmin=min(required)
    # Monotonicity of a with n means n<=m<=39 in nested panels cannot
    # give a smaller product than the separately minimized factors below.
    amin = min(invert(P_XM+ROUND,m-2) for m in range(3,40))
    ratio_min = min(invert(.0227+ROUND,n-2)/invert(.0085-ROUND,n-2) for n in range(3,40))
    assert abs(amin*ratio_min-gmin)<1e-10
    rows.append(["G_max_extra_3pct",max(G)*1.03**2/.97,None])
    rows.append(["max_fraction_X_dispersion_in_D", (max(G)/gmin)**2,None])
    rows.append(["min_uniform_slope_error_for_compatibility",
                 (sqrt((2+gmin/max(G))**2+4*(gmin/max(G)-1))-(2+gmin/max(G)))/2,None])
    # Conservative envelope for negative adjusted MI P<.05. Allow different
    # SD ratios, slopes and P rounding corners to achieve their extrema.
    t2 = ((max(G)+.0000005)/gmin)**2
    for bounds in stress()[1:]:
        label,n,_,f1,f2 = bounds[:5]
        if label=="onset" and n in (15,30) and f1==f2==1:
            u_max = bounds[9]
            ratio_max = bounds[11]
            d_min = (min(G)-.0000005)/ratio_max
            rows.append([f"min_d_n_ge_{n}",d_min,None])
            rows.append([f"max_x_negative_MI_P05_n_ge_{n}",max_x(t2,d_min,u_max),None])
    # Conditional SD ratios from all trend extractions and rounding corners.
    for label,(p,q) in UK.items():
        source = main if label=="onset" else [z for z in LINES if z["source"]==label]
        values = [float(z["B_YX"])/float(z["C_YM"])*invert(q+j,n-2)/invert(p+i,n-2)
                  for z,n,i,j in product(source,range(15,40),(-ROUND,ROUND),(-ROUND,ROUND))]
        rows.append(["SD_ratio_"+label+"_15_to_39",min(values),max(values)])
    values = [float(z["A_MX"])/invert(P_XM+i,n-2)
              for z,n,i in product(main,range(15,40),(-ROUND,ROUND))]
    rows.append(["SD_ratio_4C_15_to_39",min(values),max(values)])
    # Rejected common-row probe. The identity check takes precedence.
    probes = []
    for n in range(4,40):
        a,b,c = (invert(p,n-2) for p in (P_XM,*UK["onset"]))
        if 1+2*a*b*c-a*a-b*b-c*c>0:
            probes.append(tail(partial(c,b,a),n-3))
    rows.append(["rejected_common_rows_nominal_MI_P",min(probes),max(probes)])
    return rows


def nested():
    """Continuous scatter matrices only. No attempt to recover observations."""
    line = next(z for z in LINES if z["source"]=="pdf" and z["method"]=="peak" and z["trim"]=="0.10")
    A,B,C,A0,B0,C0 = (float(line[k]) for k in ("A_MX","B_YX","C_YM","A0","B0","C0"))
    m,n,x = 37,32,.4  # illustrative, not estimated
    mx = (C*A0+C0-B0)/(B-C*A)
    mm,my = A*mx+A0, B*mx+B0
    assert abs(my-(C*mm+C0))<1e-9
    a = invert(P_XM,m-2)
    b,c = (-invert(p,n-2) for p in UK["onset"])
    lam,k = A/a, B*c/(C*b)
    rows = [["m","n","x","lambda","k","x_ceiling","common_Xmean","common_Mmean","Ymean",
             "max_x_negative_MI_P05","u","det_corr_D","det_residual_XM","partial_MI","P_MI","R_needed","R_floor","R_possible"]]
    critical = thresholds(-b,-c,n)[1]
    x_limit = max_x((lam/k)**2,A/k,critical)
    for u in (.15,.5,c/b,.95):
        det = 1+2*b*c*u-b*b-c*c-u*u
        residual = (1-x)*(lam**2-x*k**2)-(A-x*k*u)**2
        assert det>0 and residual>0 and 0<x<1
        r = partial(c,b,u)
        reliability = b*u/c
        floor = max(b*b,u*u)
        possible = floor<=reliability<=1+1e-12
        rows.append([m,n,x,lam,k,(lam/k)**2,mx,mm,my,x_limit,u,det,residual,r,tail(r,n-3),
                     reliability,floor,possible])
    return rows


def tissue():
    rows = [["tissue","N","length_r","age_r","age_marginal_P","alpha","u_min","u_original",
             "u_zero","u_reversal","u_max","min_gain_R2_length","min_partial_length",
             "max_P_length","age_partial_u0","age_P_u0","age_partial_u_neg_0.1","age_P_u_neg_0.1"]]
    for label,(n,b,c) in JP.items():
        for B,C in ((b,c),(b-.0005,c-.0005),(b-.0005,c+.0005),
                    (b+.0005,c-.0005),(b+.0005,c+.0005),(b-.002,c+.002),(b-.002,c-.002)):
            for alpha in (.05,.025,.0125):
                r0,rm = (partial(C,B,u) for u in (0,-.1))
                rows.append([label,n,B,C,tail(C,n-2),alpha,*thresholds(B,C,n,alpha),
                             *strongest(B,C,n),r0,tail(r0,n-3),rm,tail(rm,n-3)])
    return rows


def sequence_limits():
    rows = [["n","detected","sensitivity","one_sided_upper_95"]]
    for n in (40,93):
        for sensitivity in (1.,.8,.5):
            upper = (1-.05**(1/n))/sensitivity
            assert abs((1-upper*sensitivity)**n-.05)<1e-12
            rows.append([n,0,sensitivity,upper])
    return rows


def fmt(value):
    if value is None:
        return ""
    if isinstance(value,float):
        return f"{abs(value) if abs(value)<5e-11 else value:.9f}"
    return str(value)


def run(write):
    for name,fn in [("endpoints",uk_rows),("sensitivity",stress),("consistency",line_checks),
                    ("nested",nested),("tissue",tissue),("interruptions",sequence_limits)]:
        data=fn()
        assert all(len(row)==len(data[0]) for row in data)
        content = "\n".join("\t".join(map(fmt,row)) for row in data)+"\n"
        file = HERE / (name+".tsv")
        if write:
            file.write_text(content)
        else:
            assert file.read_text()==content, f"Check {file.name}"
        print(name,len(data)-1)


if __name__=="__main__":
    args = ArgumentParser(description=__doc__)
    args.add_argument("--write",action="store_true")
    run(args.parse_args().write)
