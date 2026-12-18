"""P01–P04. Read the supporting workbook and verify aggregate constraints.
Usage: python analyze.py /path/to/jci.insight.176383.sdval.xlsx [results-directory]
"""
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.stats import t
from scipy.special import stdtridf

HASH = "d79e58a2ffc8ff023d63e66ed729ce14a53f61b1be2b957f7f29100878ac7703"
LABS = ["ALT", "AST", "CK", "Creatinine", "Glucose"]
# Aggregate r labels read manually from Supplemental Fig 5, p. 5, left to right.
S5_PROTEINS = "CA3 DUSP29 NGRN SORBS1 USP28 TTN CSRP3 NDUFS6 CORO6 DTNB MYBPC1".split()
S5_RS = {"Walking":[-.31,-.38,-.51,-.41,-.44,-.31,-.41,-.51,-.43,-.38,-.26],
         "Stairs":[-.35,-.37,-.48,-.40,-.38,-.32,-.48,-.54,-.38,-.39,-.28]}


def compatibility(data):
    """Count compatible integer degrees of freedom. No sample sizes inferred here."""
    dfs = np.arange(1,101)
    r, stat, p = [data[k].to_numpy()[:,None] for k in ["r","t","P"]]
    nih = data.Study.eq("NIH").to_numpy()[:,None]
    # Effective printed half-steps, plus a small floating-point margin.
    er = np.where(nih,5e-6,5e-10) + 1e-14
    et = np.where(nih,5e-6,np.maximum(5e-10,.5*10**(np.floor(np.log10(abs(stat)))-9))) + 1e-14
    ep = np.where(nih,1e-14,np.where(p<1e-4,.5*10**(np.floor(np.log10(p))-2),5e-10)) + 1e-14

    def permits_p(lo,hi):
        max_abs = np.maximum(abs(lo),abs(hi))
        min_abs = np.maximum(np.maximum(lo,-hi),0)
        return (lo<=hi) & (2*t.sf(max_abs,dfs)<=p+ep) & (2*t.sf(min_abs,dfs)>=p-ep)

    def from_r(y):
        return y*np.sqrt(dfs/(1-y**2))

    pairs = permits_p(stat-et,stat+et)
    joint = permits_p(np.maximum(stat-et,from_r(r-er)),np.minimum(stat+et,from_r(r+er)))
    assert (pairs.sum(axis=1)==1).all()
    inferred = pairs.argmax(axis=1)+1
    assert np.array_equal(inferred,np.rint(stdtridf(p[:,0]/2,-abs(stat[:,0]))))
    return data.assign(df=inferred, joint=joint.any(axis=1), simple_at_17=joint[:,16])


def read_workbook(path):
    assert __debug__ and Path(path).is_file()
    assert sha256(Path(path).read_bytes()).hexdigest() == HASH
    x = pd.read_excel(path, sheet_name="Fig4", header=1)
    x["row"] = x.index+3
    assert len(x)==1220 and not x.duplicated(["Protein","Study","Trait"]).any()
    missing = x[x.r.isna() | x.t.isna() | x.P.isna()]
    assert set(missing.row)==set(range(1218,1223)) and set(missing.Protein)=={"Insulin"}
    data = compatibility(x.dropna().copy())
    proteins = sorted(set(data[data.Study.eq("NIH")].Protein))
    assert len(proteins)==40
    data["class"] = np.where(data.Protein.isin(proteins),"protein","lab")
    data["Trait"] = data.Trait.replace({"Creatinine.Kinase":"CK","Creatine.Kinase":"CK"})
    data["C"] = data.t/np.sqrt(data.t**2+data.df)
    assert set(data[data["class"].eq("lab")].Protein)==set(LABS)
    return data, proteins


def run(path, out):
    out.mkdir(exist_ok=True,parents=True)

    def save(data,name):
        pd.DataFrame(data).to_csv(out/(name+".csv"),index=False,float_format="%.12g")

    data, proteins = read_workbook(path)
    ucl = data[data.Study.eq("UCL")]
    u = ucl[ucl["class"].eq("protein")]
    l = ucl[ucl["class"].eq("lab")]
    nih = data[data.Study.eq("NIH")]
    assert len(nih)==320 and len(u)==800 and len(l)==95
    assert nih.joint.all() and not ucl.joint.any()
    assert (u.df == u.Trait.map({"6MWT":15,"AST":8,"Glucose":1}).fillna(14)).all()
    records = []
    for (site,kind,trait),sample in data.groupby(["Study","class","Trait"]):
        records.append(dict(site=site,analyte=kind,trait=trait,rows=len(sample),
            t_p_df_range_min=sample.df.min(),t_p_df_range_max=sample.df.max(),
            joint_pearson=sample.joint.sum(),joint_pearson_df17=sample.simple_at_17.sum(),
            signs_differ=sum(sample.r*sample.t<0)))
    save(records,"tests")
    save(l.pivot(index="Protein",columns="Trait",values="df").reset_index(),"lab_df")

    # Rank constraint and cross-check via eigenvalues.
    m = u.pivot(index="Protein",columns="Trait",values="r").to_numpy()
    assert m.shape==(40,20)
    s = np.linalg.svd(m,compute_uv=False)
    assert np.allclose(s,np.sqrt(np.linalg.eigvalsh(m.T@m)[::-1]),rtol=1e-9)
    err = np.sqrt(m.size)*5e-10
    assert s[18] > err and s[19]>err
    save(dict(order=np.arange(1,len(s)+1),singular_value=s,
              rounding_bound=np.full(len(s),err)),"rank")

    # Pearson baseline arithmetic. The plotted SORBS1 value of -0.4 may have
    # suppressed a trailing zero. Also allow the full 0.05 half-step there.
    labels=[]
    for trait,values in S5_RS.items():
        for protein,r0 in zip(S5_PROTEINS,values,strict=True):
            z = u[u.Protein.eq(protein) & u.Trait.eq(trait)].iloc[0]
            tol = .05 if r0 == -.4 else .005
            high = abs(r0)+tol
            pmin = 2*t.sf(high*np.sqrt(17/(1-high**2)),17)
            labels.append(dict(protein=protein,trait=trait,figure4_row=z.row,
                baseline_printed_r=r0,main_minus_baseline=z.r-r0,
                main_nominal=z.P<.05,baseline_minimum_p_if_n_at_most_19=pmin,
                half_step=tol))
    labels=pd.DataFrame(labels)
    assert (labels.main_minus_baseline>labels.half_step).all()
    assert sum(labels.baseline_minimum_p_if_n_at_most_19>.05)==17
    assert labels.main_nominal.all()
    then = labels.groupby("protein").baseline_minimum_p_if_n_at_most_19.max()
    assert set(then[then<.05].index)=={"NGRN","NDUFS6"}
    significant = u.pivot(index="Protein",columns="Trait",values="P")[["Walking","Stairs"]]
    both = set(significant[(significant<.05).all(axis=1)].index)
    print("P03 additional proteins passing both Fig4 P values",sorted(both-set(S5_PROTEINS)))
    save(labels,"baseline_comparison")

    # All relevant triplets. A determinant cannot be negative if computed
    # from a single standardized set of vectors. Reversed lab pairs are duplicates.
    block = ucl.pivot(index="Protein",columns="Trait",values="r")
    for col in ["r","t","P"]:
        labs = l.pivot(index="Protein",columns="Trait",values=col).loc[LABS,LABS].fillna(1)
        assert (labs.to_numpy()==labs.to_numpy().T).all()
    mat = block.loc[LABS,LABS].fillna(1)
    eig = np.linalg.eigvalsh(mat.to_numpy())
    results=[]
    def triple(category,j,k,name,a,b,c):
        det = 1+2*a*b*c-a*a-b*b-c*c
        check = np.linalg.det([[1,a,b],[a,1,c],[b,c,1]])
        assert abs(det-check)<1e-13
        results.append(dict(category=category,first=j,second=k,third=name,determinant=det))

    for i,j,k in combinations(LABS,3):
        triple("lab",i,j,k,mat.loc[i,j],mat.loc[i,k],mat.loc[j,k])
    for j,k in combinations(LABS,2):
        for p in proteins:
            triple("protein",j,k,p,mat.loc[j,k],block.loc[p,j],block.loc[p,k])
        for item in sorted(set(block.columns)-set(LABS)):
            triple("functional",j,k,item,mat.loc[j,k],block.loc[j,item],block.loc[k,item])
    results = pd.DataFrame(results)
    # Sum of absolute first derivatives is at most 12 on [-1,1]^3.
    results["incompatible"] = results.determinant < -12*5e-10
    failures=results[results.incompatible]
    assert len(results)==560 and (failures.determinant<-.005).all()
    print("P04 failures",failures.category.value_counts().to_dict(),"lab min eigenvalue",eig[0])
    save(failures,"incompatible_triples")
    save(results.groupby("category").agg(n=("determinant","size"),
        incompatible=("incompatible","sum"),minimum_det=("determinant","min")).reset_index(),"triple_counts")
    print("P01 matches NIH",nih.joint.sum(),"UCL",ucl.joint.sum(),"P02 smallest singular values",s[-2:])


if __name__=="__main__":
    run(sys.argv[1],Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).with_name("results"))
