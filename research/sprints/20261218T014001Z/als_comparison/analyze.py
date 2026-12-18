"""P22, P23. Aggregate ALS and SBMA analyses.

Use Python 3.12. Keep the adjacent als_progression folder.
Usage: python analyze.py sbma.xlsx ana.zip alsrisc.xlsx [out] [gnpc.xlsx]
If an optional GNPC workbook is provided, only the aggregate SuppTbl5 is used.
"""
import hashlib
import importlib.util
from pathlib import Path
import re
import sys

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

sys.dont_write_bytecode = True
spec = importlib.util.spec_from_file_location("soma_source",
    Path(__file__).resolve().parents[1]/"als_progression"/"analyze.py")
soma = importlib.util.module_from_spec(spec)
spec.loader.exec_module(soma)

SWED = "b6be3803a40f7ec8a7093f4d8ec38b307a0aece81a00e21549ffce7430568ac8"
GNPC = "d9b89bff81dd8cc424d95f83b33ab0dfa2758fc024940877b631feba1ea6a541"
# Manual aggregate labels from Tebbenkamp supplemental PDF p. 6, row order.
S6 = [
 ("MEGF10 RGMA MYOM3 MYBPC2 CSRP3 CAPN3 MYOM2 CORO6",
  [-.4,-.4,-.3,-.3,-.2,-.2,-.2,-.2],[.03,.02,.62,.63,.98,.63,.66,.91]),
 ("ENO3 HSPB6 MYL11 MYBPC1 KLHL41 ACTN2 DTNB ART3",
  [-.2,-.2,-.2,-.2,-.2,-.2,-.2,-.1],[.69,.58,.52,.66,.41,.36,.41,.81]),
 ("RBFOX3 NGRN FABP3 MB MYL3 CA3 TTN NOS1",
  [-.1]*8,[.46,.33,.22,.26,.12,.19,.64,.16]),
 ("IDI2 SORBS1 MYL1 NEB MSTN TPM3 HSPA2 DUSP29",
  [-.1,-.1,-.1,-.1,-.1,-.1,-.04,-.03],[.77,.44,.79,.43,.92,.42,.38,.17]),
 ("CHCHD10 PHOSPHO1 USP28 GOT1 DMD THOP1 EDA2R NDUFS6",
  [-.01,-.01,.02,.04,.1,.1,.1,.1],[.25,.15,.37,.30,.04,.15,.83,.10])]


def read_s6(coef):
    rows = []
    for i,(labels,rs,ps) in enumerate(S6,1):
        for j,(name,r,p) in enumerate(zip(labels.split(),rs,ps,strict=True),1):
            target = "MYLPF" if name=="MYL11" else name
            beta = coef.loc[target,"UCL"]
            rows.append(dict(panel_row=i,panel_col=j,label=name,protein=target,
                  R=r,P=p,ucl_case_sign=int(np.sign(beta)),
                  changes_in_case_direction=r*beta>0))
    z = pd.DataFrame(rows)
    assert len(z)==40 and set(z.protein)==set(coef.index)
    z["BH_40"] = false_discovery_control(z.P)
    z["BH_40_lower"] = false_discovery_control(z.P-.005)
    # For the single P displayed as 0.10 also allow a 0.05 half-step.
    z["BH_40_lower_coarse"] = false_discovery_control(z.P-np.where(z.P==.10,.05,.005))
    assert (z.R<0).sum()==34 and z.changes_in_case_direction.sum()==9
    assert (z.BH_40_lower_coarse>.05).all()
    return z


def read_swedish(path,panel):
    assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==SWED
    sheets = pd.read_excel(path,sheet_name=["ST"+str(n) for n in range(5,14)],header=None)
    outcomes,domains = [],[]
    for name,s in sheets.items():
        first = 4 if name in ["ST10","ST11"] else 2
        z = s.iloc[first:].copy()
        if name!="ST7":
            assert len(z)==363 and z[0].is_unique
        if first==4:
            for i,v in z[z[0].isin(panel)].iterrows():
                for k in range(1,25,2):
                    domains.append(dict(sheet=name,protein=v[0],row=i+1,
                       domain=s.iloc[2,k],effect_ci=v[k],adjusted_p=float(v[k+1])))
        else:
            ranks = z[2].astype(float).rank(method="min")
            for i,v in z[z[0].isin(panel)].iterrows():
                outcomes.append(dict(sheet=name,protein=v[0],row=i+1,
                    effect_ci=v[1],raw_p=float(v[2]),adjusted_p=float(v[3]),
                    rank_by_raw_p=int(ranks.loc[i]),tested=len(z)))
    out = pd.DataFrame(outcomes)
    domains = pd.DataFrame(domains)
    assert len(domains)==120
    rgma = domains[domains.protein.eq("RGMA")]
    assert (rgma[rgma.sheet.eq("ST10")].adjusted_p<.05).sum()==5
    assert (rgma[rgma.sheet.eq("ST11")].adjusted_p<.05).sum()==0
    return out,domains


def compare_time(coef,s6,swed,s):
    plasma = swed[swed.sheet.eq("ST12")]
    assert set(plasma.protein)=={"RGMA","MSTN","EDA2R","MB","PHOSPHO1"}
    rows = []
    for z in plasma.itertuples():
        v = s[s.gene.eq(z.protein)]
        assert len(v)>0
        sg = np.sign(coef.loc[z.protein,"UCL"])
        b = float(z.effect_ci.split()[0])
        # A prespecified sign forms a one-direction alternative. Retain the
        # full source two-sided probabilities for compatible directions.
        # Use a within-gene Bonferroni bound over all exact reagent labels.
        aligned = v[v.d_time*sg>0]
        q = min(1.,len(v)*float(aligned.d_time_q.min())) if len(aligned) else 1.
        sw = z.raw_p if b*sg>0 else 1.
        worst = max(q,sw)
        item = s6[s6.protein.eq(z.protein)].iloc[0]
        rows.append(dict(gene=z.protein,sbma_case_sign=int(sg),
            st12_row=z.row,swedish_time_effect_ci=z.effect_ci,
            swedish_p=z.raw_p,swedish_fdr=z.adjusted_p,
            swedish_rank=z.rank_by_raw_p,matched_soma_assays=len(v),
            d_time_q_after_within_gene=q,worse_p_upper=worst,
            worse_p_x5=min(1,5*worst),worse_p_x40=min(1,40*worst),
            ucl_s6_R=item.R,ucl_s6_P=item.P))
    ans = pd.DataFrame(rows)
    assert set(ans[ans.worse_p_x40<.05].gene)=={"RGMA"}
    assert set(ans[ans.worse_p_x5<.05].gene)=={"RGMA","EDA2R","MSTN"}
    # Explicitly include all time coefficients in the relevant markers.
    reagents = s[s.gene.isin(plasma.protein)|s.multi_target_overlap]
    return ans,reagents[["row","id","gene","d_time","d_time_q","multi_target_overlap"]]


def gnpc(path,s):
    assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==GNPC
    import openpyxl
    book = openpyxl.load_workbook(path,read_only=True,data_only=True)
    x = book["SuppTbl5"]
    rows = []
    for i,u in enumerate(x.values,1):
        if i==2:
            assert list(u[71:75])==["StdBeta_ALS","p_ALS","p_ALS_fdr","p_ALS_Bonf"]
        elif i>2:
            rows.append(["seq."+str(u[0]).replace("-","."),u[4],u[6],*u[71:75],i])
    book.close()
    g = pd.DataFrame(rows,columns=["id","uni","gene","std_beta","p","q","bonf","row"])
    assert g.id.is_unique and len(g)==7289 and set(s.id).issubset(g.id)
    assert set(g[~g.id.isin(s.id)].gene)=={"HBA1|HBB","IL4I1"}
    assert ((g.q<.05)&(g.std_beta>0)).sum()==44
    assert ((g.q<.05)&(g.std_beta<0)).sum()==38
    assert np.max(abs(false_discovery_control(g.p)-g.q))<1e-8
    focal = g[g.gene.isin(["RGMA","ART3","EDA2R","HSPB6","MSTN"])]
    assert set(focal[focal.gene.isin(["RGMA","ART3"])].id)==set(soma.REAGENTS)
    return focal


def run(sbma,source,swedish,out,external):
    out.mkdir(exist_ok=True,parents=True)
    def save(rows,name):
        pd.DataFrame(rows).to_csv(out/(name+".csv"),index=False,float_format="%.12g")
    s,coef = soma.read(sbma,source)
    time = read_s6(coef)
    save(time,"sbma_followup")
    print("UCL printed and lower BH minima",time.BH_40.min(),time.BH_40_lower_coarse.min())
    endpoints,domains = read_swedish(swedish,set(coef.index))
    save(endpoints[endpoints.protein.isin(["RGMA","ART3","EDA2R","MSTN"])],"sweden_focal")
    save(domains[domains.protein.eq("RGMA")],"sweden_rgma_domains")
    times,reagents = compare_time(coef,time,endpoints,s)
    save(times,"als_time_comparison")
    save(reagents,"als_time_reagents")
    print(times.to_string(index=False))
    if external is not None:
        save(gnpc(external,s),"gnpc_cases")


if __name__=="__main__":
    run(*sys.argv[1:4],Path(sys.argv[4]) if len(sys.argv)>4 else Path(__file__).with_name("results"),
        sys.argv[5] if len(sys.argv)>5 else None)
