"""P20 and P21. Analyze aggregate published SomaScan model summaries.

Usage: python analyze.py sbma.xlsx ANA-99-393-s001.zip [output-dir]
No patient-level inputs. The reviewed source versions are checked by SHA-256.
"""
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from zipfile import ZipFile
import sys

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

SBMA = "d79e58a2ffc8ff023d63e66ed729ce14a53f61b1be2b957f7f29100878ac7703"
SOMA = "d33336ad26407041decdf01c15ca21625f5f68cd8d2ed789ad0bf0ce96402a4d"
TABLE = "Suppl Table S2 (9-24-25).xlsx"
REAGENTS = ["seq.5483.1","seq.7970.315","seq.10970.3"]
LABELS = ("id uni gene entrez target d_state d_state_q d_score d_score_q d_time d_time_q "
          "d_limma d_limma_q d_first d_first_q csf_state csf_state_q csf_score csf_score_q "
          "csf_limma csf_limma_q csf_first csf_first_q r_state r_state_q r_score r_score_q "
          "r_csf_state r_csf_state_q r_csf_score r_csf_score_q hb_plasma hb_csf").split()
ENDPOINTS = {"scores":["d_score","r_score"],
             "state":["d_state","r_state"],
             "both_and_time":["d_state","r_state","d_score","r_score","d_time"]}


def read(sbma,source):
    assert __debug__ and sha256(Path(sbma).read_bytes()).hexdigest()==SBMA
    wb = pd.read_excel(sbma,sheet_name="Fig4",header=1)
    panel = set(wb[wb.Study.eq("NIH")].Protein)
    assert len(panel)==40
    b = pd.read_excel(sbma,sheet_name="Fig2 B.D+Fig3",header=1)
    coef = b[b.Protein.isin(panel)].pivot(index="Protein",columns="Study",values="Log2FoldChange")
    assert (coef.NIH*coef.UCL>0).all()
    with ZipFile(source) as arc:
        book = arc.read(TABLE)
    assert sha256(book).hexdigest()==SOMA
    raw = pd.read_excel(BytesIO(book),sheet_name="Table S2",header=None)
    assert raw.shape==(7295,33)
    assert raw.iloc[4,[5,15,23,27]].tolist()==["PLASMA","CSF","PLASMA","CSF"]
    assert raw.iloc[6,[5,7,9,23,25]].tolist()==[
         "ALS vs. Controls","ALSFRS-R","Years Since Baseline","ALS vs. Controls","ALSFRS-R"]
    s = raw.iloc[8:].copy()
    s.columns = LABELS
    s["row"] = s.index+1
    for name in LABELS[5:]:
        s[name] = pd.to_numeric(s[name],errors="raise")
    assert len(s)==7287 and s.id.is_unique
    assert s.uni.nunique()==6400
    for name in ENDPOINTS["both_and_time"]:
        assert s[name].notna().all() and s[name+"_q"].between(0,1).all()
    assert (s.d_state_q<.05).sum()==345
    assert set(s[s.id.isin(REAGENTS)].row)=={14,15,66}
    s["matched"] = s.gene.isin(panel)
    s["multi_target_overlap"] = s.gene.fillna("").map(
        lambda g:"," in g and any(p.strip() in panel for p in g.split(",")))
    s["sbma_sign"] = s.gene.map(np.sign(coef.NIH))
    assert s.matched.sum()==35 and s[s.matched].gene.nunique()==31
    assert s[s.multi_target_overlap].id.tolist()==["seq.2765.4"]
    return s,coef


def filters(s,limit):
    state = (s.d_state_q<limit)&(s.r_state_q<limit)&(s.d_state*s.r_state>0)
    score = (s.d_score_q<limit)&(s.r_score_q<limit)&(s.d_score*s.r_score>0)
    both = state&score&(s.d_state*s.d_score<0)
    plus = both&(s.d_time_q<limit)&(s.d_time*s.d_state>0)
    first = plus&(s.d_first_q<limit)&(s.d_first*s.d_state>0)
    return dict(state=state,score=score,both=both,both_and_time=plus,
                both_time_first_visit=first)


def screen(s):
    groups = {"all":s.id.notna(),"exact":s.matched,"inclusive":s.matched|s.multi_target_overlap}
    rows = []
    for label,c in [("<.01",.01),("<.025",.025),("<.05",.05),
                    ("<=.05",np.nextafter(.05,1)),("<.10",.10)]:
        for group,include in groups.items():
            for test,passed in filters(s,c).items():
                v = s[include&passed]
                rows.append(dict(family=group,cutoff=label,test=test,
                    assayed=int(sum(include)),reagents=len(v),
                    distinct_gene_labels=v.gene.nunique(),distinct_uniprot_labels=v.uni.nunique()))
    hit = filters(s,.05)["both_and_time"]
    assert hit.sum()==22
    assert set(s[hit&s.matched].id)==set(REAGENTS[:2])
    assert (s.loc[hit&s.matched,"d_state"]*s.loc[hit&s.matched,"sbma_sign"]>0).all()
    return rows


def raw_upper(observed,lo,hi,spare=1):
    # Conditional on a complete ordinary BH-adjusted vector of size m or
    # m+1. Keep a count allowance for the one potentially missing reagent.
    m = len(observed)
    upper = np.minimum(observed*hi,1)
    lower = observed*lo
    k = np.searchsorted(np.sort(lower),upper,side="right")+spare
    return np.minimum(upper,k*upper/m),k


def validate_bound():
    # Check known raw values, ties, plateaus, rounding, and one hidden test.
    rng = np.random.default_rng(190107)
    for n in [17,341,7288]:
        for _ in range(12):
            p = rng.uniform(size=n)**6
            p[:5] = [0.,1.,.0002,.0002,.0002]
            q = false_discovery_control(p,method="bh")
            r = np.argsort(p)
            expected = np.minimum.accumulate((n*p[r]/np.arange(1,n+1))[::-1])[::-1]
            assert np.allclose(q[r],np.minimum(expected,1),rtol=1e-14,atol=1e-15)
            exact,_ = raw_upper(q,1.,1.,0)
            assert (exact>=p-1e-14).all()
            idx = rng.permutation(n)[:-1]
            display = q[idx]/rng.uniform(.9,1.1,n-1)
            upper,_ = raw_upper(display,.9,1.1)
            assert (upper>=p[idx]-1e-14).all()


def bounds(s):
    counts,details,examples = [],[],[]
    focal = s.id.isin(REAGENTS)
    n = len(s)+1
    for lo,hi in [(1.,1.),(.9,1.1),(.5,2.)]:
        raw = {}
        for name in ENDPOINTS["both_and_time"]:
            q = s[name+"_q"].to_numpy()
            v,k = raw_upper(q,lo,hi)
            raw[name] = v
            for i in np.flatnonzero(focal):
                examples.append(dict(row=s.row.iloc[i],assay=s.id.iloc[i],gene=s.gene.iloc[i],
                    endpoint=name,lower_factor=lo,upper_factor=hi,reported_q=q[i],
                    rank_ceiling=k[i],raw_p_upper=v[i]))
        for group,tests in ENDPOINTS.items():
            worst = np.maximum.reduce([raw[k] for k in tests])
            direct = s[[k+"_q" for k in tests]].max(axis=1).to_numpy()*hi
            counts.append(dict(hypothesis=group,lower_factor=lo,upper_factor=hi,
                all_assays=n,bonferroni_below_05=int(sum(n*worst<.05)),
                below_05_two_directions=int(sum(2*n*worst<.05)),
                exact_matches=35,exact_matches_below_05=int(sum(s.matched&(35*worst<.05)))))
            for i in np.flatnonzero(focal):
                details.append(dict(row=s.row.iloc[i],assay=s.id.iloc[i],gene=s.gene.iloc[i],
                    hypothesis=group,lower_factor=lo,upper_factor=hi,
                    direct_q_x35=min(1,35*direct[i]),direct_q_x36=min(1,36*direct[i]),
                    bh_bound_x35=min(1,35*worst[i]),bh_bound_x36=min(1,36*worst[i]),
                    bh_bound_x7288=min(1,n*worst[i]),
                    bh_bound_x7288_x2=min(1,2*n*worst[i]),
                    bh_bound_x7288_x4=min(1,4*n*worst[i]),
                    bh_bound_x7288_x6=min(1,6*n*worst[i]),
                    direct_q_x36_x6=min(1,216*direct[i])))
            if lo==.9 and group=="both_and_time":
                assert set(s[n*worst<.05].gene)=={"ART3","TNNT2"}
            if group=="scores":
                assert (4*n*worst[s.id.isin(REAGENTS[:2])]<.05).all()
    return counts,details,examples


def launch(sbma,source,out):
    out.mkdir(exist_ok=True,parents=True)
    def save(rows,name):
        pd.DataFrame(rows).to_csv(out/(name+".csv"),index=False,float_format="%.12g")
    validate_bound()
    s,coef = read(sbma,source)
    save(screen(s),"threshold_counts")
    counts,details,examples = bounds(s)
    save(counts,"bound_counts")
    save(details,"focal_bounds")
    save(examples,"focal_ranks")
    # Restrict the extracts to the candidate panel. Avoid copying entire source tables.
    labels = ["row","id","uni","gene","matched","multi_target_overlap","sbma_sign"]
    z = s.loc[s.matched|s.multi_target_overlap,labels].copy()
    for key,value in filters(s,.05).items():
        z[key] = value
    save(z,"matched_assays")
    save(coef.reset_index().assign(has_exact_soma_label=lambda x:x.Protein.isin(
        s.loc[s.matched,"gene"]))[["Protein","has_exact_soma_label"]],"coverage")
    focal = s[s.id.isin(REAGENTS)].copy()
    keys = ["row","id","gene"]
    for name in ENDPOINTS["both_and_time"]+["d_first","d_limma","csf_state","csf_score",
                                         "r_csf_state","r_csf_score"]:
        keys.extend([name,name+"_q"])
    save(focal[keys],"focal_source")
    print("P20 five-criterion hits",sum(filters(s,.05)["both_and_time"]))
    print(pd.DataFrame(details).query('lower_factor==.9').to_string(index=False))


if __name__=="__main__":
    launch(sys.argv[1],sys.argv[2],Path(sys.argv[3]) if len(sys.argv)>3 else Path(__file__).with_name("results"))
