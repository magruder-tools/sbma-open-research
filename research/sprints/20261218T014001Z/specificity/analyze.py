"""P15 and P17. Cross-check the SBMA panel against published selected lists.
Run after the sibling als_effects and als_progression scripts are available.
"""
from pathlib import Path
import importlib.util,sys
from hashlib import sha256
from xml.etree import ElementTree as ET
import pandas as pd
import numpy as np
sys.dont_write_bytecode=True
BASE=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location("soma",BASE/"als_progression"/"analyze.py")
soma=importlib.util.module_from_spec(spec)
spec.loader.exec_module(soma)
RAN="e2743bc967621fcd8b5d6959412500acbf390e00f715a8c473059242abb35e62"
STEM="2f995163058b034bb431439455b93c5df759c8af4feef50356fd097d63fa2f8b"


def read_ran(filename):
    assert sha256(Path(filename).read_bytes()).hexdigest()==RAN
    a=pd.read_excel(filename,sheet_name="Suppl Table S1",header=2,nrows=137)
    assert a.Protein.is_unique and a.padj.max()<.05 and len(a)==137
    a["state_row"]=a.index+4
    a=a[["Protein","Estimate","padj","state_row"]].set_index("Protein")
    b=pd.read_excel(filename,sheet_name="Suppl Table S2",header=None,skiprows=5,nrows=94)
    b.columns=["Protein","primary_years","converters_years","preonly_years"]
    b["time_row"]=b.index+6
    b=b.set_index("Protein").apply(lambda col:pd.to_numeric(col.where(col!=".",np.nan),errors="raise"))
    assert b.index.is_unique and set(b.index)<=set(a.index)
    assert b.iloc[:,:3].notna().sum().tolist()==[92,73,52]
    return a.join(b)


def read_exercise(filename):
    assert sha256(Path(filename).read_bytes()).hexdigest()==STEM
    doc=ET.parse(filename)
    t=doc.find('.//table-wrap[@id="acn370035-tbl-0002"]')
    rows=[]
    for j,tr in enumerate(t.findall(".//tbody/tr"),1):
        _,gene,uni,values=["".join(x.itertext()).strip() for x in tr]
        a,b=map(float,values.split("|"))
        rows.append(dict(table2_body_row=j,gene=gene,UniProt=uni,
                     max_fold_BMD=a,max_fold_LGMDR9=b))
    assert len(rows)==26
    return pd.DataFrame(rows).set_index("gene")


def main(sbma,ana,ran,exercise,out):
    out.mkdir(exist_ok=True,parents=True)
    def save(x,name):
        pd.DataFrame(x).to_csv(out/(name+".csv"),index=False,float_format="%.13g")
    a,coef=soma.read(sbma,ana)
    prior=pd.read_csv(BASE/"als_effects"/"results"/"equivalence.csv").set_index("protein")
    s=prior[["P14","ALS_Table1","both_ALS_BH"]].copy()
    assert set(s.index)==set(coef.index)
    assert prior.loc[prior.both_ALS_BH,["same_discovery","same_replication"]].all().all()
    assert prior.loc[prior.ALS_Table1,"same_discovery"].all()
    s["direction_SBMA"]=np.sign(coef.NIH).astype(int)
    a=a[a.matched].copy()
    a["both_state"]=soma.filters(a,.05)["state"]
    a["same_state"]=a.both_state & (a.d_state*a.sbma_sign>0)
    distinct=lambda df:set(df.gene)
    s["Soma_covered"]=s.index.isin(distinct(a))
    s["Soma_replicated"]=s.index.isin(distinct(a[a.both_state]))
    s["Soma_same"]=s.index.isin(distinct(a[a.same_state]))
    s["Soma_opposite"]=s.index.isin(distinct(a[a.both_state & ~a.same_state]))
    s=s.join(read_ran(ran))
    s["Ran_state"]=s.Estimate.notna()
    s["Ran_same"]=s.Estimate*s.direction_SBMA>0
    s["Ran_primary"]=s.primary_years.notna()
    s["Ran_converters"]=s.converters_years.notna()
    s["Ran_preonly"]=s.preonly_years.notna()
    s["Ran_all_models"]=s.Ran_primary & s.Ran_converters & s.Ran_preonly
    s["forecast_union"]=s.ALS_Table1 | s.Soma_replicated | s.Ran_primary
    s["union_same_state"]=s.ALS_Table1 | s.Soma_same | (s.Ran_primary & s.Ran_same)
    s["strict_union"]=s.both_ALS_BH | s.Soma_same | (s.Ran_all_models & s.Ran_same)
    s["all_three"]=s.both_ALS_BH & s.Soma_same & s.Ran_all_models & s.Ran_same
    e=read_exercise(exercise)
    s=s.join(e[e.index.isin(s.index)])
    assert len(s)==40
    s["exercise_list"]=s.table2_body_row.notna()
    save(s.reset_index(),"panel")
    names=[c for c in s if s[c].dtype==bool and c!="P14"]
    groups=[]
    for label,g in [("all_40",s),("P14_19",s[s.P14]),("other_21",s[~s.P14]),
                    ("Soma_covered",s[s.Soma_covered])]:
        groups.append(dict(group=label,n=len(g),**{k:int(g[k].sum()) for k in names}))
    print(pd.DataFrame(groups).to_string(index=False))
    save(groups,"groups")
    aa=a[a.gene.isin(["HSPB6","PHOSPHO1","ART3","RGMA","EDA2R","TTN"])]
    save(aa[["gene","uni","id","row","d_state","d_state_q","r_state","r_state_q",
           "d_score","d_score_q","r_score","r_score_q","d_time","d_time_q","hb_plasma"]],"Soma_focal")
    print(s[s.all_three].index.to_list())
    print(s.loc[["HSPB6","TTN","PHOSPHO1","ART3","RGMA","EDA2R"]].to_string())


if __name__=="__main__":
    main(*sys.argv[1:5],Path(sys.argv[5]) if len(sys.argv)>5 else Path(__file__).with_name("results"))
