"""P17, P18, P19, P24, P26, P27. Four aggregate log2 contrasts.

python analyze.py sbma.xlsx discovery.txt replication.txt PMC12532604.1.xml [outdir]
Run with assertions enabled. No access to individual measurements or notebook outputs.
"""
import argparse
from hashlib import sha256
from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.special import stdtr, stdtridf, stdtrit
from scipy.stats import false_discovery_control, t

HERE = Path(__file__).resolve().parent
HASHES = (
    "d79e58a2ffc8ff023d63e66ed729ce14a53f61b1be2b957f7f29100878ac7703",
    "3ff99d416ee4c2e198a1e60d89f12a62a99a363a0cfaf0466ab7804577746912",
    "114cfc4dd781709deffbaf2770bee2ce1f35de044785b6fe71d1a6012a62a943",
    "b5150150c5a9d1d1a6dfa17fce83914ae13499be4d68815bba1ab15094f41154")
LABS = ("ALT AST CK Cholesterol Creatinine FFA Free_Testosterone GGT GH "
        "Glucose IGF1 Insulin Testosterone Triglycerides").split()
COHORTS = ["NIH", "UCL", "ALSd", "ALSr"]
INFLATIONS = [1, 1.05, 1.1, 1.2, 1.3, np.sqrt(2)]
AGE = 1.2 * np.sqrt(7.5 * 28 / (14 * (7.75**2 + 7.25**2)))


def save(frame, name):
    pd.DataFrame(frame).to_csv(args.out / (name + ".csv"), index=False, float_format="%.12g")


def holm(p):
    values = np.asarray(p)
    assert np.all((values >= 0) & (values <= 1))
    order = np.argsort(values)
    raw = values[order] * np.arange(len(values), 0, -1)
    adjusted = np.minimum(1, np.maximum.accumulate(raw)[np.argsort(order)])
    assert np.all(adjusted >= values) and np.all(adjusted <= len(values) * values + 1e-15)
    return adjusted


def load():
    for path, expected in zip((args.sbma, args.discovery, args.replication, args.article), HASHES):
        assert sha256(path.read_bytes()).hexdigest() == expected
    x = pd.read_excel(args.sbma, sheet_name="Fig2 B.D+Fig3", header=1)
    x["row"] = x.index + 3
    x = x[~x.Protein.isin(LABS)].rename(columns={"Log2FoldChange": "beta"})
    frames = [x[x.Study.eq(k)].set_index("Protein") for k in COHORTS[:2]]
    for path in [args.discovery, args.replication]:
        y = pd.read_table(path).rename(columns={"logFC": "beta", "P.Value": "P", "adj.P.Val": "padj"})
        y["row"] = y.index + 2
        y["se"] = y.beta / y.t
        frames.append(y.set_index("Assay"))
    summary = []
    for key, f in zip(COHORTS, frames):
        assert np.all(f.se > 0)
        assert max(abs(f.beta / f.se - f.t)) < 1e-10
        f["df"] = stdtridf(f.P / 2, -abs(f.t))
        errp = max(abs(2 * stdtr(f.df, -abs(f.t)) - f.P))
        errq = max(abs(false_discovery_control(f.P) - f.padj))
        assert errp < 1e-10 and errq < 1e-10
        summary.append(dict(cohort=key, rows=len(f), names=f.index.nunique(),
                            adjusted_below_05=sum(f.padj < .05), df_min=f.df.min(), df_max=f.df.max(),
                            max_abs_p_error=errp, max_abs_BH_error=errq))
    save(summary, "input_checks")
    assert [len(f) for f in frames] == [2925, 2923, 2886, 2886]
    dup = set.union(*(set(f.index[f.index.duplicated()]) for f in frames))
    assert dup == set("CXCL8 IDO1 IL6 LMOD1 SCRIB TNF".split())
    for f in frames[2:]:
        assert all(f.loc[k].Panel.nunique() == 4 for k in dup)
    shared = sorted(set.intersection(*(set(f.index) for f in frames)) - dup)
    assert len(shared) == 2857
    p14 = pd.read_csv(args.detection)
    robust = (p14.groupby("protein").auc_subset_below_worst.min() > .9).rename("P14")
    p = pd.read_excel(args.sbma, sheet_name="Fig4", header=1)
    panel = set(p[p.Study.eq("NIH")].Protein)
    assert set(robust.index) == panel and panel.issubset(shared)
    assert len(panel) == 40 and sum(robust) == 19
    table = {"".join(row.find("td").itertext()) for row in
             ET.parse(args.article).findall('.//table-wrap[@id="Tab1"]//tbody/tr')}
    assert len(table) == 33
    return frames, sorted(dup), table, shared, robust


def grid(frames, dup):
    out = []
    for f, n in zip(frames[:2], [30, 63]):
        r = f.AboveLOD * n / 100
        off = set(f.index[abs(r - np.rint(r)) > 1e-8])
        assert off <= set(dup)
        assert max(abs(4 * r - np.rint(4 * r))) < 1e-8
        for k in dup:
            a = f.loc[k]
            # Test smaller denominators, allowing absolute 1e-8 count error.
            possible = [m for m in range(1, 4*n+1)
                        if abs(a.AboveLOD*m/100 - round(a.AboveLOD*m/100)) < 1e-8]
            out.append(dict(site=a.Study, marker=k, row=a.row, percent=a.AboveLOD,
                            single_n=n, single_fraction_count=r[k], fits_single=k not in off,
                            denominator_x4=4*n, numerator_x4=round(4*r[k]),
                            smallest_possible_denominator=min(possible),
                            fits_any_smaller_single_denominator=min(possible) < n,
                            distance_to_NIH_beta_grid=abs(a.beta*150000 - round(a.beta*150000))))
    assert sum(not v["fits_single"] for v in out) == 3
    save(out, "four_panel_checks")


def thresholds(frames, table, panel):
    d, r = frames[2:]
    assert set(d[(d.padj < .05) & (abs(d.beta) > .5)].index) == table
    ids = sorted(table)
    assert np.all(d.loc[ids].beta * r.loc[ids].beta > 0)
    assert set(r.index[(r.padj < .05) & (abs(r.beta) <= .5)]) & table == {"ART3", "HSPB6", "MB"}
    out = []
    for key, f in zip(COHORTS[2:], [d, r]):
        for margin in [0., np.log2(1.4), .5]:
            sub = f[(f.padj < .05) & (abs(f.beta) > margin)]
            out.append(dict(split=key, additional_abs_beta_cutoff=margin, assay_rows=len(sub),
                            distinct_names=sub.index.nunique(), table1_overlap=len(set(sub.index) & table),
                            SBMA_overlap=len(set(sub.index) & set(panel))))
    save(out, "ALS_cutoffs")


def equivalence(frames, panel, table):
    a, b, c, d = [f.loc[panel.index] for f in frames]
    assert np.all(a.beta * b.beta > 0)
    tab = pd.DataFrame(dict(protein=panel.index, P14=panel, ALS_Table1=panel.index.isin(table),
                            same_discovery=a.beta*c.beta > 0, same_replication=a.beta*d.beta > 0,
                            both_ALS_BH=(c.padj < .05) & (d.padj < .05)))
    ps = []
    for key, delta in [("half", .5), ("twenty_pct", np.log2(1.2))]:
        p = np.maximum.reduce([stdtr(y.df, (abs(y.beta) - delta) / y.se) for y in [c, d]])
        tab[key + "_p"] = p
        tab[key + "_Holm40"] = holm(p)
        ps.append(p)
    for key, q in zip(["half", "twenty_pct"], np.split(holm(np.concatenate(ps)), 2)):
        tab[key + "_Holm80"] = q
    save(tab, "equivalence")
    assert sum(tab.same_discovery) == 40 and sum(tab.same_replication) == 38
    assert sum(tab.both_ALS_BH) == 11 and sum(tab.ALS_Table1) == 22
    assert sum(tab.half_Holm40 < .05) == 5 and sum(tab.twenty_pct_Holm40 < .05) == 1
    return tab


def marginal(delta, a, b, d, e):
    """Upper end of a bracket for the equal-split, marginal-only test."""
    lo = np.zeros_like(delta)
    hi = np.ones_like(delta)
    for _ in range(46):
        mid = (lo + hi) / 2
        too_small = -a * stdtrit(d, mid/2) - b * stdtrit(e, mid/2) > delta
        lo = np.where(too_small, mid, lo)
        hi = np.where(too_small, hi, mid)
    return hi


def optimistic(delta, a, b, d, e):
    """Lower bound on the best possible split of two marginal t tails. Not a P value."""
    # For delta >= 0 the derivative divided by delta is
    # t_pdf((1-u) delta/b, e)/b - t_pdf(u delta/a, d)/a. It increases with u.
    lo, hi = np.zeros_like(delta), np.ones_like(delta)
    for _ in range(43):
        u = (lo + hi) / 2
        negative = t.logpdf((1-u)*delta/b, e) - np.log(b) < t.logpdf(u*delta/a, d) - np.log(a)
        lo = np.where(negative, u, lo)
        hi = np.where(negative, hi, u)
    # Each nonnegative term is evaluated at its own most favorable endpoint.
    lower = stdtr(d, -hi*delta/a) + stdtr(e, -(1-lo)*delta/b)
    upper = stdtr(d, -lo*delta/a) + stdtr(e, -(1-hi)*delta/b)
    assert np.all(upper - lower < 1e-9)
    return lower


def arrays(x):
    return (x[k].to_numpy(float) for k in ("beta", "se", "df"))


def pair(x, y, direction, shift, run_optimistic):
    xb, a, d = arrays(x)
    yb, b, e = arrays(y)
    delta = direction * (xb-yb)
    if shift:
        delta -= AGE * a
        d = np.full_like(d, 27)
        a = a * np.sqrt((28 + AGE**2) / 27)
    # The final two-sided conjunction clips to one whenever delta <= 0 in either
    # indispensable pair in each direction. Zeroing a negative delta is equivalent.
    nonnegative = np.maximum(delta, 0)
    scale = np.sqrt(a*a + b*b)
    welch_df = scale**4 / (a**4/d + b**4/e)
    if shift:
        # For any smaller adjusted variance, the minimum Welch df over the
        # possible interval is attained at zero or the upper endpoint.
        welch_df = np.minimum(welch_df, e)
    ans = {"welch": stdtr(welch_df, -nonnegative / scale),
           "marginal": marginal(nonnegative, a, b, d, e)}
    if run_optimistic:
        ans["optimistic_floor"] = optimistic(nonnegative, a, b, d, e)
    for infl in INFLATIONS:
        key = "min_df_" + ("sqrt2" if infl > 1.4 else f"{infl:.2f}")
        ans[key] = stdtr(np.minimum(d, e), -nonnegative / (infl * scale))
    return delta, ans


def contrasts(cohorts, panel):
    a, b, c, d = cohorts
    main = pd.DataFrame(dict(protein=a.index, SBMA40=a.index.isin(panel.index)))
    origin = []
    for key, x in zip(COHORTS, cohorts):
        main[key] = x.beta.to_numpy()
        origin.append(x.assign(cohort=key, protein=x.index))
    counts, detail = [], []
    for age in [False, True]:
        directions = []
        for direction in [1, -1]:
            v = [pair(x, y, direction, age and x is a, not age) for x in [a, b] for y in [c, d]]
            directions.append((np.minimum.reduce([z[0] for z in v]),
                               {key: np.maximum.reduce([z[1][key] for z in v]) for key in v[0][1]}))
        suffix = "_age" if age else ""
        main["min_gap" + suffix] = np.maximum(directions[0][0], directions[1][0])
        for key in directions[0][1]:
            p = np.minimum(1, 2 * np.minimum(directions[0][1][key], directions[1][1][key]))
            q = holm(p)
            bonf = np.minimum(1, len(p) * p)
            use = q < .05
            counts.append(dict(age_sensitivity=age, method=key, n=len(p),
                               Holm_below_05=sum(use), Bonf_below_05=sum(bonf < .05),
                               Holm_SBMA40=sum(use & main.SBMA40),
                               proteins=" ".join(main.loc[use, "protein"])))
            if key in ["welch", "marginal", "min_df_1.00", "optimistic_floor"]:
                main[key + "_Holm" + suffix] = q
            select = use | main.SBMA40 | main.protein.isin(["ENPP2", "NEFL", "ALDH3A1"])
            detail.append(pd.DataFrame(dict(protein=main.loc[select, "protein"], age_sensitivity=age,
                                            method=key, two_sided_or_floor=p[select], Holm=q[select],
                                            Bonferroni=bonf[select])))
    save(counts, "contrast_counts")
    save(pd.concat(detail), "contrast_sensitivity")
    keep = main.SBMA40 | (main.welch_Holm < .05) | (main.marginal_Holm < .05)
    save(main[keep], "contrasts")
    data = pd.concat(origin, ignore_index=True)
    cols = ["protein", "cohort", "row", "Panel", "beta", "se", "t", "df", "P", "padj", "AboveLOD"]
    save(data.loc[data.protein.isin(main.loc[keep, "protein"]), cols], "focal_inputs")
    assert set(main.loc[main.marginal_Holm < .05, "protein"]) == {"NEFL"}
    assert set(main.loc[main.welch_Holm < .05, "protein"]) == {
        "NEFL", "ALDH3A1", "ENPP2", "TTN", "MYL3", "TPM3", "FABP3"}
    assert np.all(main.optimistic_floor_Holm <= main.marginal_Holm + 1e-10)
    assert main.loc[main.protein.eq("TTN"), "optimistic_floor_Holm"].iloc[0] > .12
    return main


def check_ttn(cohorts):
    out = []
    for i in [0, 1]:
        for j in [2, 3]:
            x, y = [cohorts[k].loc["TTN"] for k in [i, j]]
            delta = x.beta - y.beta
            objective = lambda u: t.sf(u*delta/x.se, x.df) + t.sf((1-u)*delta/y.se, y.df)
            opt = minimize_scalar(objective, bounds=(0., 1.), method="bounded", options={"xatol": 1e-13})
            floor = optimistic(np.array([delta]), x.se, y.se, x.df, y.df)[0]
            assert abs(opt.fun - floor) < 1e-12
            eq = marginal(np.array([delta]), x.se, y.se, x.df, y.df)[0]
            assert abs(-x.se*stdtrit(x.df, eq/2) - y.se*stdtrit(y.df, eq/2) - delta) < 1e-7
            out.append(dict(SBMA=COHORTS[i], ALS=COHORTS[j], gap=delta, equal_split_p=eq,
                            optimistic_allocation=opt.x, optimistic_floor=floor,
                            optimistic_times_two_and_2857=floor*2*2857))
    save(out, "TTN_splits")


if __name__ == "__main__":
    assert __debug__
    ap = argparse.ArgumentParser(description=__doc__)
    for argument in ["sbma", "discovery", "replication", "article"]:
        ap.add_argument(argument, type=Path)
    ap.add_argument("out", nargs="?", type=Path, default=HERE / "results")
    ap.add_argument("--detection", type=Path, default=HERE.parent / "assay/results/detection_sensitivity.csv")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    frames, dup, table, shared, panel = load()
    grid(frames, dup)
    thresholds(frames, table, panel.index)
    cohorts = [f.loc[shared].copy() for f in frames]
    equiv = equivalence(cohorts, panel, table)
    main = contrasts(cohorts, panel)
    check_ttn(cohorts)
    print("All checks passed for", len(shared), "shared markers.")
