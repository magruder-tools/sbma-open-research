"""P05, P07, P08 and P09. Read the public supporting workbook and save aggregate checks.

Usage: python analyze.py /path/to/jci.insight.176383.sdval.xlsx [results-directory]
Requires Python 3.12 with numpy, pandas, scipy and openpyxl. Run with assertions enabled.
"""
import hashlib
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.special import stdtridf
from scipy.stats import false_discovery_control, pearsonr, t

HASH = "d79e58a2ffc8ff023d63e66ed729ce14a53f61b1be2b957f7f29100878ac7703"
SHEET = "Fig2 B.D+Fig3"
LABS = set(("ALT AST CK Cholesterol Creatinine FFA Free_Testosterone GGT GH "
            "Glucose IGF1 Insulin Testosterone Triglycerides").split())
path = Path(sys.argv[1])
out = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(__file__).with_name("results")
out.mkdir(exist_ok=True, parents=True)
assert __debug__ and hashlib.sha256(path.read_bytes()).hexdigest() == HASH


def save(rows, name):
    pd.DataFrame(rows).to_csv(out / (name + ".csv"), index=False, float_format="%.12g")


def bh(p):
    """Compare SciPy to a direct monotone step-up adjustment."""
    v = np.asarray(p)
    check = np.minimum.accumulate((np.sort(v) * len(v) / np.arange(1, len(v)+1))[::-1])[::-1]
    result = false_discovery_control(v, method="bh")
    assert np.max(np.abs(np.sort(result) - np.minimum(1., check))) < 1e-12
    return result


x = pd.read_excel(path, sheet_name=SHEET, header=1)
x["row"] = x.index + 3
assert len(x) == 5862 and not x.duplicated(["Study", "Protein"]).any()
assert not x.isna().any().any()
assert set(x.Study) == {"NIH", "UCL"}
assert abs(x.Log2FoldChange/x.se - x.t).max() < 1e-12
x["grid_dist"] = abs(150000*x.Log2FoldChange - np.rint(150000*x.Log2FoldChange))
x["df_est"] = stdtridf(x.P / 2, -abs(x.t))
x["P_error_28"] = abs(2*t.sf(abs(x.t), 28) - x.P)
x["P_error_27"] = abs(2*t.sf(abs(x.t), 27) - x.P)
n = x[x.Study.eq("NIH")].copy()
n["BH_common"] = bh(n.P)
n["raw_rank"] = n.P.rank()
labs = n[n.Protein.isin(LABS)].copy()
proteins = n[~n.Protein.isin(LABS)].copy()
u = x[x.Study.eq("UCL")].copy()
assert [len(i) for i in [proteins, labs, u]] == [2925, 14, 2923]
assert set(proteins.Protein) - set(u.Protein) == {"ARHGAP25", "SMAD1"}
assert not set(u.Protein) - set(proteins.Protein)
assert proteins.P_error_28.max() < 1e-13 and proteins.P_error_27.min() > 1e-10
assert proteins.grid_dist.max() < 1e-8
assert labs.grid_dist.min() > .05
assert sum(u.grid_dist < 1e-8) == 0
assert np.allclose(labs.df_est, np.where(labs.Protein.eq("GH"), 26, 27), atol=1e-6)
assert max(abs(bh(proteins.P)-proteins.padj)) < 1e-12
assert max(abs(bh(u.P)-u.padj)) < 1e-12
summary = []
for label, data in [("NIH proteins", proteins), ("NIH labs", labs), ("UCL proteins",u)]:
    summary.append(dict(group=label, tests=len(data),
        near_integer_times_150000=sum(data.grid_dist < 1e-8),
        min_grid_distance=data.grid_dist.min(), max_grid_distance=data.grid_dist.max(),
        matches_t_28=sum(data.P_error_28 < 1e-10*data.P), matches_t_27=sum(data.P_error_27 < 1e-10*data.P),
        df_min=data.df_est.min(), df_max=data.df_est.max(),
        max_p_error_28=data.P_error_28.max(), min_p_error_27=data.P_error_27.min(),
        max_abs_difference_separate_BH=max(abs(bh(data.P)-data.padj))))
save(summary, "case_control_models")

# P07. No re-fitting of the discovery family after selecting high detection.
filters = [("no_detection_filter", 0, False), ("at_least_50", 50, False), ("over_50", 50, True)]
counts = []
for rule, bound, strict in filters:
    def passed(z):
        return z[(z.padj < .05) & ((z.AboveLOD > bound) if strict else (z.AboveLOD >= bound))]

    a, b = passed(proteins), passed(u)
    joined = a.merge(b, on="Protein", suffixes=("_nih","_ucl"), validate="one_to_one")
    same = joined[joined.Log2FoldChange_nih * joined.Log2FoldChange_ucl > 0]
    for kind, subset, cototal in [("site", None, None), ("both_sites", joined, len(joined)),
                                  ("same_direction", same, len(same))]:
        z, y = ((a.Log2FoldChange, b.Log2FoldChange) if subset is None
                else (subset.Log2FoldChange_nih, subset.Log2FoldChange_ucl))
        counts.append(dict(detection=rule, restriction=kind,
            NIH_total=len(z), UCL_total=len(y), NIH_over_half=sum(abs(z)>.5), UCL_over_half=sum(abs(y)>.5),
            both_over_half=None if cototal is None else sum((abs(z)>.5) & (abs(y)>.5))))
save(counts,"selection_counts")
assert [len(i) for i in (a,b,joined,same)] == [185,280,46,40]
panel = set(same.Protein)
fig4 = pd.read_excel(path, sheet_name="Fig4", header=1)
assert panel == set(fig4[fig4.Study.eq("NIH")].Protein)
assert set(same.loc[abs(same.Log2FoldChange_nih)<=.5,"Protein"]) == {"NGRN"}
assert set(same.loc[abs(same.Log2FoldChange_ucl)<=.5,"Protein"]) == {"NGRN","THOP1"}
# P09. Figure 2E uses t statistics. The log2 contrast uses a different scale.
r, p = pearsonr(joined.t_nih, joined.t_ucl)
assert abs(r - .7765363322642421) < 1e-11
save([dict(n=46, r_t=r, nominal_p_t=p, r_log2=pearsonr(
    joined.Log2FoldChange_nih,joined.Log2FoldChange_ucl).statistic)],"fig2e")

# P05. Worst-case envelope over one extra common linear age slope.
# Table 1 shows means (SD) 57.6 (7.8) and 58.7 (7.3), both n=15.
# Bound each rounded mean/SD by +/-0.05. Do not round q in the analysis.
d, h = 28, 7.5
age_gap_max, age_ss_min = 1.2, 14*(7.75**2 + 7.25**2)
q = age_gap_max*np.sqrt(h*d/age_ss_min)
s = proteins.copy()
s["min_abs_age_t"] = np.sqrt(np.maximum(0, s.t**2-q**2)*(d-1)/(d+q**2))
s["max_age_p"] = 2*t.sf(s.min_abs_age_t, d-1)
s["max_age_BH"] = bh(s.max_age_p)
s["age_log2_low"] = s.Log2FoldChange - q*s.se
s["age_log2_high"] = s.Log2FoldChange + q*s.se
# Compute the corresponding BH upper bound with the observed laboratory P held fixed.
all_max = pd.concat([s.max_age_p, labs.P])
all_bh_max = pd.Series(bh(all_max), index=all_max.index)
s["max_age_BH_including_labs"] = all_bh_max
focus = s[s.Protein.isin(panel)].copy()
assert (focus.age_log2_low*focus.age_log2_high>0).all()
assert (focus.max_age_BH < .05).all()
# Each of the 40 rows is an aggregate check only. No measurements are regenerated.
save(focus[["Protein", "row", "age_log2_low", "age_log2_high", "min_abs_age_t",
            "max_age_p", "max_age_BH", "max_age_BH_including_labs"]].sort_values("Protein"),"age_bounds")

# Independent check. Refit full-rank linear models to artificial, centered, equal-arm vectors.
# No source subject observations are used. t0 and se fix the synthetic group mean and residual norm.
g = np.repeat([0.,1.],15)
unit = np.tile(np.arange(-7.,8.),2)
unit /= np.linalg.norm(unit)
orth = np.tile(np.arange(-7.,8.)**2,2)
orth -= orth.mean()
orth /= np.linalg.norm(orth)
assert abs(unit @ orth)<1e-12
age = g*age_gap_max + unit*np.sqrt(age_ss_min)
X = np.column_stack([np.ones(30),g,age])
V = np.linalg.inv(X.T@X)
for row in focus.itertuples():
    for rho in [-.99, -.6, 0., q/row.t, .6, .99]:
        residual = np.sqrt(d*h)*row.se*(rho*unit + np.sqrt(1-rho*rho)*orth)
        y = g*row.Log2FoldChange + residual
        coef = np.linalg.lstsq(X,y,rcond=None)[0]
        var = np.linalg.norm(y - X@coef)**2 / (d-1)
        actual_t = coef[1]/np.sqrt(var*V[1,1])
        calculated_t = (row.t-rho*q)*np.sqrt((d-1)/((d+q*q)*(1-rho*rho)))
        assert abs(actual_t-calculated_t) < 1e-9
        assert abs(actual_t) + 1e-9 >= row.min_abs_age_t
        if rho == q/row.t:
            assert abs(abs(actual_t)-row.min_abs_age_t)<1e-9

# P08. Tied adjusted values are possible. A strict reversal of raw P order cannot
# arise when ordinary BH is applied to the same vector of P values.
labs["bh_labs_only"] = bh(labs.P)
labs["bh_each_plus_proteins"] = [bh(np.append(proteins.P,z))[-1] for z in labs.P]
labs["BH_upper_proteins_age"] = all_bh_max
labs["P_times_2939_over_padj"] = 2939*labs.P/labs.padj
labs["rank_using_protein_max_p"] = all_max.rank()
assert (labs.BH_upper_proteins_age >= labs.padj).all()
assert (abs(labs.BH_common - labs.padj)>1e-12).all()
save(labs[["Protein","row","raw_rank","P_times_2939_over_padj","BH_common",
           "bh_labs_only","bh_each_plus_proteins","BH_upper_proteins_age",
           "rank_using_protein_max_p"]],"lab_checks")
ck = labs.loc[labs.Protein.eq("CK")].iloc[0]
actn = focus.loc[focus.Protein.eq("ACTN2")].iloc[0]
assert ck.P < actn.P and ck.padj > actn.padj
ck_summary = dict(n=len(focus), lower_raw_p=sum(focus.P<ck.P),
    lower_stored_padj=sum(focus.padj<ck.padj), lower_common_BH=sum(focus.BH_common<ck.BH_common),
    upper_bound_raw_p_below_ck=sum(focus.max_age_p<ck.P))
save([ck_summary],"ck_comparison")
print("Verified NIH t/P matches, grid and selection. Worst age effect in SE units", q)
print("Largest age BH ceiling", focus.max_age_BH.max(), "with fixed labs", focus.max_age_BH_including_labs.max())
print("CK",ck_summary)
