"""P30–36. Audit published regression summaries, using no participant data.

python analyze.py jci.insight.176383.sdval.xlsx [outdir] [--quick]
The full replay includes an exhaustive search through one billion denominators.
--quick checks the reported values and skips only the large enumeration steps.
"""
import argparse
from decimal import Decimal as Dec, getcontext
from hashlib import sha256
from itertools import product
from math import ceil, floor, gcd, isqrt, sqrt
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import numpy as np
import pandas as pd
from scipy.special import stdtr, stdtridf

getcontext().prec = 65
HASH = "d79e58a2ffc8ff023d63e66ed729ce14a53f61b1be2b957f7f29100878ac7703"
D = 452841853
C = 51068662
TOL_H = Dec("0.1")
LABS = ("ALT AST CK Cholesterol Creatinine FFA Free_Testosterone GGT GH "
        "Glucose IGF1 Insulin Testosterone Triglycerides").split()


def save(rows, name):
    pd.DataFrame(rows).to_csv(args.out / (name+".csv"), index=False, float_format="%.12g")


def read():
    assert sha256(args.file.read_bytes()).hexdigest() == HASH
    s = pd.read_excel(args.file, sheet_name="Fig2 B.D+Fig3", header=1)
    s["row"] = s.index + 3
    s["df"] = stdtridf(s.P/2, -abs(s.t))
    with ZipFile(args.file) as arc:
        sheet = ET.fromstring(arc.read("xl/worksheets/sheet2.xml"))
    # Use the original decimal strings, avoiding intermediate binary rounding.
    entries = {}
    for row in sheet.findall(".//{*}row"):
        r = int(row.attrib["r"])
        if 3 <= r <= 5864:
            cells = {x.attrib["r"][0]: x.findtext("{*}v") for x in row.findall("{*}c")}
            entries[r] = tuple(Dec(cells[key]) for key in "CDE")
    for j, field in enumerate(["beta_dec", "se_dec", "t_dec"]):
        s[field] = s.row.map(lambda i: entries[i][j])
    assert np.all(abs(s.beta_dec.astype(float) - s.Log2FoldChange) < 1e-13)
    u = s[s.Study.eq("UCL")]
    is_boundary = abs(u.df - 56) < 1e-6
    a, b = u[is_boundary].copy(), u[~is_boundary].copy()
    assert len(a) == 119 and len(b) == 2804
    panel = pd.read_excel(args.file, sheet_name="Fig4", header=1)
    assert not set(a.Protein).intersection(panel[panel.Study.eq("NIH")].Protein)
    assert max(abs(2*stdtr(56, -abs(a.t))-a.P)) < 3e-13
    assert min(abs(2*stdtr(55, -abs(a.t))-a.P)) > 1e-7
    assert min(abs(2*stdtr(57, -abs(a.t))-a.P)) > 1e-7
    nih = s[s.Study.eq("NIH")]
    controls = {"UCL_other": b, "NIH_proteins": nih[~nih.Protein.isin(LABS)],
                "NIH_labs": nih[nih.Protein.isin(LABS)]}
    return a, controls


def nearby(value):
    return abs(value-round(value))


def scan(values, bound, tolerance):
    """Screen in double precision with slack, then certify survivors on decimal strings."""
    assert max(abs(v) for v in values) < 50000
    v = np.array([float(x) for x in values])
    survivors = []
    for first in range(1, bound+1, 1000000):
        mult = np.arange(first, min(first+1000000, bound+1))
        for x in v:
            if not len(mult):
                break
            y = x*mult
            # At bound <= 1e9 the conservative floating error margin is <= 0.05.
            slack = 1e-15*(abs(x)*bound + 1)
            mult = mult[abs(y-np.rint(y)) <= float(tolerance) + slack]
        survivors += [int(m) for m in mult if all(nearby(int(m)*x) <= tolerance for x in values)]
    return survivors


def coefficient_checks(a):
    basic = []
    for n0 in range(8, 20):
        for n1 in range(32, 56):
            k = int(np.lcm(n0, n1))
            v = [nearby(k*10000*x) for x in a.beta_dec]
            basic.append((n0, n1, k, sum(i < Dec("0.000001") for i in v)))
    assert max(x[-1] for x in basic) == 0
    x = sorted([10000*b for b in a.beta_dec], key=abs)
    if not args.quick:
        assert scan(x, 10_000_000, Dec("0.001")) == []
        for start in range(0, 100, 20):
            assert scan(x[start:start+15], 10_000_000, Dec("0.008")) == []
        assert scan(x[:20], 1_000_000_000, TOL_H) == [D, 2*D]
    checks = []
    for name, sample in [("smallest_20", x[:20]), ("other_99", x[20:])]:
        for m in [D-1, D, D+1, 2*D]:
            dist = [nearby(q*m) for q in sample]
            checks.append(dict(subset=name, denominator=m, n=len(dist),
                               pass_count=sum(delta <= TOL_H for delta in dist),
                               max_distance=float(max(dist))))
    save(checks, "coefficient_search")
    assert all(nearby(D*xi) < TOL_H for xi in x)


def integer_inputs(frame):
    res = []
    for v in frame.itertuples():
        b, s = v.beta_dec, v.se_dec
        hd = D*10000*b
        qd = D*10**8*(b*b+56*s*s)
        res.append((v.row, v.Protein, hd, qd))
    return sorted(res, key=lambda row: row[3])


def integer_fit(frame, show_rows=False):
    """Use h and the nearest permissible Q in the mod 2C residue class."""
    assert D % 2 == 1 and gcd(D, 2*C) == 1
    inv = pow(D, -1, 2*C)
    results = []
    for v in frame.itertuples():
        beta, se = v.beta_dec, v.se_dec
        hd = D*10000*beta
        qd = D*10**8*(beta*beta+56*se*se)
        h = round(hd)
        residue = (inv*h*h) % (2*C)
        q = residue+2*C*round((qd-residue)/(2*C))
        k = (D*q-h*h)//C
        assert k*C == D*q-h*h and k % 2 == 0 and k > 0
        b_model = Dec(h)/(D*10000)
        se_model = (Dec(k*C)/(56*10**8*D*D)).sqrt()
        t_model = b_model/se_model
        results.append(dict(protein=v.Protein, row=v.row, d_effective=v.df,
            h_distance=float(abs(hd-h)), Q_distance=float(abs(qd-q)),
            beta_error=float(abs(b_model-beta)), se_error=float(abs(se_model-se)),
            t_error=float(abs(t_model-v.t_dec)), p_error=abs(2*stdtr(56, -abs(float(t_model)))-v.P)))
    r = pd.DataFrame(results)
    if show_rows:
        save(r, "boundary_checks")
    return r


def compare(a, controls):
    summary = []
    for name, frame in {"UCL_boundary": a, **controls}.items():
        r = integer_fit(frame, name == "UCL_boundary")
        h_ok, q_ok = r.h_distance <= .1, r.Q_distance <= 5000
        summary.append(dict(group=name, n=len(r), h_pass=sum(h_ok), Q_pass=sum(q_ok),
            both=sum(h_ok&q_ok), max_h=r.h_distance.max(), max_Q=r.Q_distance.max(),
            max_beta_error=r.beta_error.max(), max_se_error=r.se_error.max(),
            max_t_error=r.t_error.max(), max_P_error=r.p_error.max()))
    assert [s["both"] for s in summary] == [119, 0, 0, 0]
    save(summary, "group_checks")


def remainders(m, c, h, q):
    g = gcd(m, c)
    if h*h % g:
        return float("inf")
    mod = c//g
    w = (pow(m//g, -1, mod)*(h*h//g)-q) % mod
    return min(w, mod-w)


def first_search(inputs):
    # Replicate the original n=59, 8 to 17 control, 120-unit search.
    ordered = sorted(inputs)
    out = []
    for scale in range(1, 12):
        m = scale*D
        tested = 0
        hits = []
        last = 0
        for a in range(8, 18):
            ab = a*(59-a)
            for offset in range(ab):
                if (offset**2 + 59*m) % ab:
                    continue
                for gap in range(offset, 120*ab+1, ab):
                    c = (gap**2+59*m)//ab
                    tested += 1
                    for ix, (_, _, h, q) in enumerate(ordered, 1):
                        dev = remainders(m, c, scale*round(h), scale*round(q))
                        if dev > 5000*scale:
                            last = max(last, ix)
                            break
                    else:
                        hits.append((a, 59-a, gap, c))
        out.append(dict(scale=scale, tested=tested, passed=len(hits),
                        longest_failure=last, candidates=str(hits)))
    assert out[0]["tested"] == 4800 and out[0]["passed"] == 1
    save(out, "initial_design_scan")


def reverse_pair(pair, tolerance, scale=1, min_gcd=1_000_000):
    # For M'=kD, this gcd is formed after factoring k from both numerators.
    def choices(row):
        h, q = map(round, row[2:])
        return [D*(scale*q+offset)-scale*h*h for offset in
                range(-tolerance*scale, tolerance*scale+1)]
    a, b = map(choices, pair)
    return {g for x, y in product(a, b) if (g := gcd(x, y)) >= min_gcd}


def reverse_gcd(inputs, background):
    rows = []
    for group, data in [("boundary", inputs), ("other_UCL", background)]:
        for tol in [30, 100, 500]:
            chain = None
            for i in range(0, 12, 2):
                pair = data[i:i+2]
                values = reverse_pair(pair, tol)
                chain = values if chain is None else {gcd(x,y) for x,y in product(chain, values)
                                                      if gcd(x,y) >= 1_000_000}
                rows.append(dict(group=group, allowance=tol, row1=pair[0][0], row2=pair[1][0],
                    pair_gcd_options=len(values), pair_single=next(iter(values)) if len(values)==1 else "",
                    running_options=len(chain), common_single=next(iter(chain)) if len(chain)==1 else ""))
                if group == "boundary" and i >= 4:
                    assert chain == {2*C}
            if group == "other_UCL":
                assert not chain
    save(rows, "reverse_gcd")


def scaled_gcd(inputs):
    out = []
    for scale in range(1, 12):
        bound = 28_000_000
        if args.quick:
            common = {2*C*scale}
        else:
            vals = [reverse_pair(inputs[i:i+2], 75, scale, bound) for i in [2, 4, 0]]
            common = vals[0]
            for v in vals[1:]:
                common = {gcd(x,y) for x,y in product(common,v) if gcd(x,y) >= bound}
            assert common == {2*C*scale}
        # Candidate c must divide k*g, or k*g/2 for odd kD.
        m = scale*D
        maximum = scale*max(common)//(2 if m%2 else 1)
        # c/m >= 4/n >= 1/16 for n<=64 by the unadjusted binary contrast.
        candidates = [maximum//i for i in range(1, maximum*16//m+1) if maximum%i==0]
        fits = []
        for c in candidates:
            if all(remainders(m, c, scale*round(h), scale*round(q)) <= 5000*scale
                   for _, _, h, q in inputs):
                for n in range(58, 65):
                    for a in range(1, n//2+1):
                        v = a*(n-a)*c-n*m
                        if v >= 0 and isqrt(v)**2 == v:
                            fits.append((a, n-a, isqrt(v), c))
        expected = [(11,48,15703*isqrt(scale),scale*C)] if scale in [1,4,9] else []
        assert fits == expected
        out.append(dict(scale=scale, common_gcd_after_factor=max(common),
                        possible_C=len(candidates), square_fits=len(fits), candidates=str(fits)))
    save(out, "scaled_gcd")


def all_designs(data, scale, outcome_unit, max_sd=5):
    # Allow multiple neighboring h values rather than assuming h rounds exactly
    # after changing the denominator or increasing measurement precision.
    m, s = D*scale, outcome_unit
    limits = [(ceil((h-TOL_H)*scale*s), floor((h+TOL_H)*scale*s), round(q*scale*s*s))
              for _, _, h, q in data[:12]]
    hits, tested = [], 0
    n = 59
    for a in range(1, n//2+1):
        ab = a*(n-a)
        # Mean gap = L/(ab), pooled variance = M/(ab(n-2)).
        limit = isqrt(max_sd**2 * ab * m // (n-2))
        for offset in range(ab):
            if (offset**2+n*m)%ab:
                continue
            for delta in range(offset, limit+1, ab):
                c = (delta**2+n*m)//ab
                tested += 1
                g = gcd(m,c)
                mod = c//g
                inv = pow(m//g, -1, mod)
                for lo, hi, q in limits:
                    if not any((h*h)%g==0 and abs((inv*(h*h//g)-q+mod//2)%mod-mod//2) <= 100*scale*s*s
                               for h in range(lo, hi+1)):
                        break
                else:
                    hits.append((a,n-a,delta,c))
    expected = [(11,48,15703*isqrt(scale),scale*C)] if scale in [1,4,9] else []
    assert hits == expected
    return dict(scale=scale, decimals=4 if s==1 else 5, tested=tested, passed=len(hits),
                candidates=str(hits))


def age_bounds():
    base = 3*18*9.35**2
    controls = 11*10.75**2
    rows = []
    for name, cap, k in [("baseline_ages_only", 0, 0),
                         ("all_intervals", 34, (3+sqrt(5))/2),
                         ("per_person_interval_means", 17, 8)]:
        interval_ss = (cap*13.5**2+max(0,cap-1)*4.85**2)/144
        upper = controls+(sqrt(base)+sqrt(k*interval_ss))**2
        for units in [1,10,12]:
            needed = D/(11*48*units**2)
            rows.append(dict(summary=name, units_per_year=units, max_within_ss_years2=upper,
                             required_within_ss_years2=needed, fits_upper=needed <= upper,
                             abs_mean_difference_years=15703/(11*48*units),
                             pooled_sd_years=sqrt(needed/57)))
    save(rows, "age_sensitivity")


def det(a):
    # Integer cofactor recursion only for small synthetic matrices.
    if len(a) == 1:
        return int(a[0,0])
    return sum((-1)**j * int(a[0,j]) * det(np.delete(a[1:],j,axis=1)) for j in range(len(a)))


def validate_arithmetic():
    rng = np.random.default_rng(435)
    for n in [19,22,31]:
        for _ in range(45):
            group = np.repeat([0,1], [n//3,n-n//3])
            z = rng.integers(-9,10,n)
            y = rng.integers(-80,80,n)
            u = np.column_stack((np.ones(n, int),z))
            x = np.column_stack((u,group))
            m, c = det(x.T @ x), det(u.T @ u)
            v = np.column_stack((x,y))
            w = np.column_stack((u,y))
            h = det(x.T @ np.column_stack((u,y)))
            q, k = det(w.T @ w), det(v.T @ v)
            assert m*q-h*h == c*k
            assert m%2 == 0 or k%2 == 0
            a, b = sum(group==0), sum(group==1)
            assert a*b*c-n*m == (a*sum(z[group==1])-b*sum(z[group==0]))**2
            beta = np.linalg.lstsq(x,y,rcond=None)[0]
            s2 = ((y-x @ beta)**2).sum()/(n-3) * np.linalg.inv(x.T @ x)[-1,-1]
            assert abs(m*beta[-1]-h) < 1e-6
            assert abs(m*(beta[-1]**2+(n-3)*s2)-q) < 1e-5


def boundary_demo():
    # Artificial repeated measures. No fitting or simulation of source subjects.
    n, clusters = 24, 6
    h = np.repeat(np.eye(clusters), 4, axis=0)
    x = np.column_stack([np.ones(n), np.arange(n)>=12, np.tile([-3,-1,1,3],6)])
    z = np.tile([1.,-1.,-1.,1.],6)*np.repeat(np.arange(1,7),4)
    y = z+x @ np.array([1.,2.,.6])
    rows = []
    for reml in [True,False]:
        nu = n-x.shape[1] if reml else n
        sigma = np.linalg.norm(z)/sqrt(nu)
        def evaluate(theta,s):
            v = np.eye(n)+theta**2*h @ h.T
            w = np.linalg.inv(v)
            g = x.T @ w @ x
            err = y-x @ np.linalg.solve(g,x.T @ w @ y)
            dev = np.linalg.slogdet(v)[1]+2*nu*np.log(s)+err @ w @ err/s**2
            if reml:
                dev += np.linalg.slogdet(g)[1]
            return dev,s*s*np.linalg.inv(g)[1,1]
        d0,var = evaluate(0,sigma)
        assert all(evaluate(q,sigma)[0] > d0 for q in [.01,.1,.5,1.,5.])
        eps = 2e-4
        dp,vp = evaluate(0,sigma+eps)
        dm,vm = evaluate(0,sigma-eps)
        derivative = (vp-vm)/(2*eps)
        hessian = (dp+dm-2*d0)/(eps*eps)
        # With the even theta dependence both the theta derivative of v
        # and the mixed theta-sigma second derivative vanish at theta=0.
        df = 2*var**2/(derivative**2*2/hessian)
        assert abs(df-nu) < 1e-4
        rows.append(dict(synthetic=True, REML=reml, rows=n, fixed_parameters=x.shape[1],
                         expected_df=nu, numerical_df=df))
    save(rows, "synthetic_boundary")


if __name__ == "__main__":
    assert __debug__
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("file", type=Path)
    ap.add_argument("out", nargs="?", type=Path, default=Path(__file__).with_name("results"))
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    validate_arithmetic()
    boundary_demo()
    a, controls = read()
    compare(a, controls)
    coefficient_checks(a)
    print("Coefficient checks passed.", flush=True)
    inputs = integer_inputs(a)
    first_search(inputs)
    reverse_gcd(inputs, integer_inputs(controls["UCL_other"]))
    scaled_gcd(inputs)
    save([all_designs(inputs,m,s) for s in [1,10] for m in range(1,12)], "precision_scan")
    age_bounds()
    print("All checks passed.", "Quick replay." if args.quick else "Full enumeration.")
