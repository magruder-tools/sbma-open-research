"""P10, P11, P12, P16. Internal checks on a public table of aggregate correlations.

Run with Python 3.12 from any directory. Keep the adjacent traits folder.
    python analyze.py /path/to/jci.insight.176383.sdval.xlsx [output_directory]
All data operations are over published summary statistics, never participants.
"""
from itertools import combinations
from pathlib import Path
import sys
import os
import importlib.util

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
sys.dont_write_bytecode = True
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy.stats import t as student
spec = importlib.util.spec_from_file_location("trait_source",
        Path(__file__).resolve().parents[1]/"traits"/"analyze.py")
reader = importlib.util.module_from_spec(spec)
spec.loader.exec_module(reader)
read_workbook = reader.read_workbook

LAB = ["ALT","CK","Creatinine"]
FOCAL = ["EDA2R","RGMA"]


def split_blocks(data):
    all_ucl = data[data.Study.eq("UCL")].copy()
    protein = all_ucl[all_ucl["class"].eq("protein")]
    lab = all_ucl[all_ucl.Protein.isin(LAB)]
    items = sorted(set(protein.Trait)-set(LAB+["6MWT","AST","Glucose"]))
    f = protein[protein.Trait.isin(items)]
    b = protein[protein.Trait.isin(LAB)]
    pairs = lab[lab.Trait.isin(LAB) & (lab.Protein<lab.Trait)]
    g = lab[lab.Trait.isin(items)]
    walk = lab[lab.Trait.eq("6MWT")]
    assert [len(z) for z in (f,b,pairs,g,walk)] == [560,120,3,42,3]
    assert all((z.df==14).all() for z in (f,b,pairs,walk))
    assert (g.df==13).all()
    assert ((f.r*f.t<0).sum(),(b.r*b.t<0).sum()) == (53,6)
    return f,b,pairs,g,walk


def fit_model(z, held, reverse=False):
    # P10. The theta parameterization ensures the residual square root is positive.
    if reverse:
        z = z.assign(r=z.C,C=z.r)
    labels = sorted(set(z.Protein) | set(z.Trait))
    n = len(labels)
    i,j = np.array([(labels.index(p),labels.index(q))
                     for p,q in zip(z.Protein,z.Trait,strict=True)]).T
    c,r = z.C.to_numpy(),z.r.to_numpy()
    def error(x):
        return np.sin(x[i])*np.sin(x[j]) + c*np.cos(x[i])*np.cos(x[j]) - r
    def jac(x):
        a = np.zeros((len(z),n))
        a[np.arange(len(z)),i] = np.cos(x[i])*np.sin(x[j])-c*np.sin(x[i])*np.cos(x[j])
        a[np.arange(len(z)),j] = np.cos(x[j])*np.sin(x[i])-c*np.sin(x[j])*np.cos(x[i])
        return a[~held]
    fits = []
    for seed in range(5):
        fit = least_squares(lambda x:error(x)[~held],
              np.random.default_rng(seed).normal(0,.35,n),jac=jac,
              bounds=(-np.pi/2,np.pi/2),ftol=1e-14,xtol=1e-14,gtol=1e-14,max_nfev=1000)
        e = error(fit.x)
        fits.append((np.mean(e[~held]**2),fit.x,e))
    mse,x,e = min(fits,key=lambda v:v[0])
    summary = dict(n_train=sum(~held),n_held=sum(held),
           train_rmse=np.sqrt(mse),train_max=np.max(abs(e[~held])),
           held_rmse=np.sqrt(np.mean(e[held]**2)),held_max=np.max(abs(e[held])))
    loading = pd.Series(np.sin(x),index=labels)
    return summary,loading


def test_nonlinear(f,b,pairs,g,walk):
    a = pd.concat([b,pairs])
    blocks = {"protein_item":f, "protein_lab_plus_pairs":a, "lab_item":g,
              "protein_lab_plus_pairs_and_lab_walk":pd.concat([a,walk]),
              "pooled_protein_item_lab_plus_pairs":pd.concat([f,a])}
    summaries = []
    for name,z in blocks.items():
        if name=="protein_item":
            held = np.arange(len(z))%8==0
        elif name=="protein_lab_plus_pairs":
            held = (z.Protein.isin(FOCAL)&z.Trait.eq("Creatinine")).to_numpy()
        else:
            held = np.arange(len(z))%max(8,len(z)//5)==0
        for reverse in [False,True]:
            stats,_ = fit_model(z,held,reverse)
            if not reverse and not name.startswith("pooled"):
                assert stats["held_max"]<1e-8
            summaries.append(dict(block=name,reverse=reverse,**stats))
    return summaries


def elimination(r,s,c,d,eps):
    # P16. First use a conventional floating point least squares fit.
    A = np.column_stack((s*s*(1-c*c)-d*d,r*r*(1-d*d)-c*c,
                     c*c+d*d,-2*r*s*c*d,-2*r*s,2*c*d))
    y = -r*r*d*d-s*s*c*c
    x,_,rank,sig = np.linalg.lstsq(A,y,rcond=None)
    assert rank==6
    # Verify enclosures for every physical solution. Round observed inputs
    # and a left inverse to fixed decimals, then evaluate the residual bound
    # with arbitrary-precision integers. See README for the derivation.
    Q,T = 10**14,10**12
    R,S,C,D = [np.rint(a*Q).astype(np.int64).astype(object) for a in (r,s,c,d)]
    m = np.column_stack((S*S*(Q**2-C*C)-D*D*Q**2,R*R*(Q**2-D*D)-C*C*Q**2,
         (C*C+D*D)*Q**2,-2*R*S*C*D,-2*R*S*Q**2,2*C*D*Q**2))
    rhs = -R*R*D*D-S*S*C*C
    L = np.rint(np.linalg.pinv(A)*T).astype(np.int64).astype(object)
    scale = T*Q**4
    remainder = np.eye(6,dtype=object)*scale-L@m
    center = np.array([v/scale for v in L@rhs],float)
    # eps covers the input half-step and conversion to the 1/Q grid.
    radius = (np.array([v/scale for v in abs(remainder).sum(axis=1)])+
              32*eps*np.array([v/T for v in abs(L).sum(axis=1)])+1e-12)
    assert np.allclose(A,np.array(m/Q**4,float),rtol=0,atol=1e-12)
    return x,center,radius,sig[0]/sig[-1],np.mean((A@x-y)**2)**.5


def pair_solutions(z,name,eps,reverse):
    source = z[~z.Protein.isin(FOCAL)]
    R,C = [source.pivot(index="Protein",columns="Trait",values=col)
           for col in ("r","C")]
    if reverse:
        R,C = C,R
    rows = []
    for j,k in combinations(R.columns,2):
        x,cen,rad,cond,rmse = elimination(*(a.to_numpy() for a in
                                 (R[j],R[k],C[j],C[k])),eps)
        if reverse:
            assert max((cen+rad)[:2])<0
        else:
            assert min((cen-rad)[:2])>0 and max((cen+rad)[:2])<1
            assert abs(cen[4])>rad[4]
        rows.append(dict(block=name,reverse=reverse,n=len(source)//len(R.columns),
              first=j,second=k,rank=6,condition=cond,rmse=rmse,
              first_squared=x[0],second_squared=x[1],product=x[4],
              first_lower=cen[0]-rad[0],first_upper=cen[0]+rad[0],
              second_lower=cen[1]-rad[1],second_upper=cen[1]+rad[1],
              product_lower=cen[4]-rad[4],product_upper=cen[4]+rad[4]))
    return pd.DataFrame(rows)


def directions(sol,anchor):
    # Deterministic point estimate from alphabetically first pair containing
    # each trait. Bounds use intersection across all pairs and account for
    # the point estimate itself being outside this intersection if rounded.
    assert not sol.reverse.any()
    values,bounds = {},{}
    for row in sol.itertuples():
        for name,estimate,lo,hi in [(row.first,row.first_squared,row.first_lower,row.first_upper),
                                    (row.second,row.second_squared,row.second_lower,row.second_upper)]:
            values.setdefault(name,np.sqrt(estimate))
            old = bounds.get(name,(0.,1.))
            bounds[name] = (max(old[0],np.sqrt(lo)),min(old[1],np.sqrt(hi)))
    for row in sol.itertuples():
        if anchor in [row.first,row.second]:
            other = row.first if anchor==row.second else row.second
            values[other] *= np.sign(row.product)
    for row in sol.itertuples():
        assert np.sign(values[row.first]*values[row.second])==np.sign(row.product)
    widths = {}
    for label,(lo,hi) in bounds.items():
        assert lo<=hi
        widths[label] = max(abs(abs(values[label])-lo),abs(abs(values[label])-hi))+1e-12
    return pd.Series(values),pd.Series(widths)


def solve_two(h,load,uncert,labels,eps):
    # Solve for the common direction a and its complement sqrt(1-a^2).
    # If M_true z = r_true and ||z||inf<=1, any left inverse N of M gives
    # ||z - N r||inf <= ||I-NM||inf + ||N||inf*(||delta M||inf+||delta r||inf).
    r,c = [h.loc[labels,key].to_numpy(float) for key in ("r","C")]
    q = load.loc[labels].to_numpy()
    u = uncert.loc[labels].max()
    assert max(abs(q))+u<.8   # |d sqrt(1-q²)/dq| < 2 on this interval
    M = np.column_stack((q,np.sqrt(1-q*q)*c))
    N = np.linalg.inv(M)
    d = np.linalg.norm(np.eye(2)-N@M,np.inf)+np.linalg.norm(N,np.inf)*(3*u+2*eps)+1e-12
    x = np.linalg.solve(M,r)
    assert x[1]>0
    norm = np.linalg.norm(x)
    z = x/norm
    return z,np.linalg.cond(M),norm,d+np.max(abs(z-x))


def lab_item_directions(g,load,uncert,eps):
    items,errors = {},{}
    for name,h in g.groupby("Trait"):
        h = h.set_index("Protein")
        fits = [solve_two(h,load,uncert,list(labels),eps) for labels in combinations(LAB,2)]
        best = min(fits,key=lambda out:out[-1])
        items[name],errors[name] = best[0][0],best[-1]
    return pd.Series(items),pd.Series(errors)


def row_loadings(block,load,uncert,eps):
    values,radii = {},{}
    for name,h in block.groupby("Protein"):
        h = h.set_index("Trait")
        best = min((solve_two(h,load,uncert,list(pair),eps)
                    for pair in combinations(load.index,2)),key=lambda out:out[-1])
        values[name],radii[name] = best[0][0],best[-1]
    return pd.Series(values),pd.Series(radii)


def compare(a,b,label):
    x,dx = a
    y,dy = b
    assert set(x.index)==set(y.index)
    gap = abs(abs(x)-abs(y))
    return pd.DataFrame(dict(comparison=label,name=x.index,absolute_first=abs(x),
        absolute_second=abs(y),gap=gap,uncertainty_sum=dx+dy,
        excludes_common_loading=gap>(dx+dy))).reset_index(drop=True)


def predict_lab_t(b,pairs,load,uncert):
    # No held-out t or P value enters any predictor. Fixed d=14 from other cells.
    rows = []
    def check(target,a,h,bval,kappa,norm):
        C = (target.r-a*bval)/(h*np.sqrt(1-bval*bval))
        t = C*np.sqrt(14/(1-C*C))
        p = 2*student.sf(abs(t),14)
        rows.append(dict(protein_or_lab=target.Protein,trait=target.Trait,
             workbook_row=target.row,marginal_r=target.r,estimated_partial=C,
             predicted_t=t,observed_t=target.t,error_t=t-target.t,
             predicted_p=p,observed_p=target.P,error_p=p-target.P,
             focal_condition=kappa,focal_solution_norm=norm))
    for p in FOCAL:
        rows_p = b[b.Protein.eq(p)]
        h = rows_p[rows_p.Trait.isin(["ALT","CK"])].set_index("Trait")
        z,cond,norm,_ = solve_two(h,load,uncert,["ALT","CK"],3e-9)
        check(rows_p[rows_p.Trait.eq("Creatinine")].iloc[0],
                  z[0],z[1],load.Creatinine,cond,norm)
    for target in pairs.itertuples():
        a = load[target.Protein]
        check(target,a,np.sqrt(1-a*a),load[target.Trait],None,None)
    ans = pd.DataFrame(rows)
    assert ans.error_t.abs().max()<1e-6
    return ans


def aggregate_score_grid(n):
    # All possible sums and sums of squares. No vectors of individual scores.
    states = {(0,0)}
    for _ in range(n):
        states = {(s+x,v+x*x) for s,v in states for x in range(5)}
    return np.array(sorted({(s%n,n*v-s*s) for s,v in states if n*v-s*s>0})).T


def integer_screen(items,n,tol,cap=100000):
    # Necessary integer constraints. Neither observed scores nor covariates are inferred.
    sx,dx = aggregate_score_grid(n)
    all_d = np.arange(1,cap+1)
    possible = []
    for a in range(n):
        d = all_d[((all_d+a*a)%n==0)&(((all_d+a*a)//n-a)%2==0)]
        possible.append(np.column_stack((a+0*d,d)))
    cand = np.vstack(possible)
    assert tol*np.sqrt(cap*max(dx))<.5  # nearest integer is the only candidate
    for r in items:
        keep = np.zeros(len(cand),bool)
        for start in range(0,len(cand),800):
            a,d = cand[start:start+800].T
            denom = np.sqrt(d[:,None]*dx)
            k = np.rint(r*denom).astype(np.int64)
            ok = (np.abs(r-k/denom)<=tol+1e-14) & ((k+a[:,None]*sx)%n==0)
            keep[start:start+800] = ok.any(axis=1)
        cand = cand[keep]
        if len(cand)==0:
            return []
    return sorted(set(cand[:,1]))


def screen(fdata,gdata):
    rows = []
    for name,df,(items,errors) in [("protein_item",14,fdata),("lab_item",13,gdata)]:
        assert errors.max()<1e-6
        for k in [1,2,3,4]:
            n = df+2+k
            for tol in ([1e-11,1e-6] if k==1 else [1e-6]):
                d = integer_screen(items,n,tol)
                binary = n*n//4
                age = n*18*9.35**2
                rows.append(dict(block=name,df=df,nominal_n=n,tolerance=tol,
                   max_loading_error=errors.max(),candidate_count=len(d),
                   D_values=" ".join(map(str,d)),deletion_D=n-1,binary_D_max=binary,
                   CAG_D_max=13**2*binary,age_D_max=age,
                   meets_age_limit=sum(v<=age for v in d),
                   min_SD=(np.sqrt(d[0]/(n*(n-1))) if d else None)))
                if k==1:
                    assert d==([16474,32948,65896] if df==14 else [30679])
    return rows


def main(file,out):
    out.mkdir(parents=True,exist_ok=True)
    def save(z,name):
        pd.DataFrame(z).to_csv(out/(name+".csv"),index=False,float_format="%.14g")
    data,_ = read_workbook(file)
    f,b,pairs,g,walk = split_blocks(data)
    nonlinear = test_nonlinear(f,b,pairs,g,walk)
    print(pd.DataFrame(nonlinear).to_string(index=False))
    save(nonlinear,"nonlinear")
    blocks = {"protein_item":(f,1e-13),"protein_lab":(b,3e-9),
              "lab_item_transposed":(g.rename(columns={"Protein":"Trait","Trait":"Protein"}),1e-13)}
    sol = pd.concat([pair_solutions(z,name,e,reverse) for name,(z,e) in blocks.items()
                     for reverse in [False,True]],ignore_index=True)
    assert len(sol)==194
    save(sol,"elimination")
    def subset(name):
        return sol[sol.block.eq(name)&~sol.reverse]
    labdirs = directions(subset("protein_lab"),"Creatinine")
    predictions = predict_lab_t(b,pairs,*labdirs)
    print(predictions.to_string(index=False))
    save(predictions,"withheld_tests")
    fdata = directions(subset("protein_item"),"Walking")
    gdirs = directions(subset("lab_item_transposed"),"Creatinine")
    gdata = lab_item_directions(g,*gdirs,1e-13)
    diffs = pd.concat([compare(row_loadings(f,*fdata,1e-13),row_loadings(b,*labdirs,3e-9),
                               "proteins_in_item_vs_lab"),
                       compare(fdata,gdata,"items_in_protein_vs_lab"),
                       compare(labdirs,gdirs,"labs_in_protein_vs_item")])
    print(diffs.groupby("comparison").agg({"excludes_common_loading":"sum","gap":["min","max"]}))
    save(diffs,"common_loading")
    results = screen(fdata,gdata)
    print(pd.DataFrame(results).to_string(index=False))
    save(results,"integer_screen")
    # Selected rows to distinguish signs of marginal and t-derived summaries.
    focus = data[data.Protein.isin(FOCAL)&data.Trait.isin(["Creatinine","Walking","Stairs"])]
    save(focus[["Study","Protein","Trait","row","r","t","df","C","P"]],"focal_rows")


if __name__=="__main__":
    main(sys.argv[1],Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).with_name("results"))
