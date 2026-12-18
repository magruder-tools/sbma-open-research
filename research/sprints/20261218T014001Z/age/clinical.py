"""P40. Aggregate monthly and fractional-year sensitivity checks.
Run with the original JCI supporting workbook and the sibling partial/ and traits/ folders.
"""
from math import sqrt, ceil, isqrt
import os, sys, importlib.util
from pathlib import Path
os.environ["OPENBLAS_NUM_THREADS"]="1"
sys.dont_write_bytecode = True
import numpy as np
import pandas as pd

spec=importlib.util.spec_from_file_location("partial",
         Path(__file__).resolve().parents[1]/"partial"/"analyze.py")
parts=importlib.util.module_from_spec(spec)
spec.loader.exec_module(parts)
V19=18*9.35**2
V12=11*10.75**2
W=452841853/(11*48*144)
TOL=2e-8


def get_items(path):
    data,_=parts.read_workbook(path)
    f,_,_,g,_=parts.split_blocks(data)
    fs=parts.pair_solutions(f,"protein_item",1e-13,False)
    fdata=parts.directions(fs,"Walking")
    gt=g.rename(columns={"Protein":"Trait","Trait":"Protein"})
    gs=parts.pair_solutions(gt,"lab_item_transposed",1e-13,False)
    gdirs=parts.directions(gs,"Creatinine")
    gdata=parts.lab_item_directions(g,*gdirs,1e-13)
    return fdata,gdata


def fast(items,n,tol,cap):
    # Generate candidates with the largest absolute loading before applying P12.
    sx,dx=parts.aggregate_score_grid(n)
    order=np.argsort(-abs(items))
    values=np.asarray(items)[order]
    r=abs(values[0])
    assert r>tol
    # If k/sqrt(d D_X) is within tol of r, then k^2/(r^2 D_X)
    # differs from d by <= d*((1+tol/r)^2-1). Round the upper limit up.
    radius=ceil(cap*((1+(tol+1e-14)/r)**2-1)+1e-6)
    cand=[]
    for den in np.unique(dx):
        k=np.arange(1,ceil((r+tol+1e-14)*np.sqrt(cap*den))+1,dtype=np.int64)
        center=np.rint(k*k/(r*r*den)).astype(np.int64)
        for j in range(-radius,radius+1):
            d0=center+j
            ok=(d0>0)&(d0<=cap)
            ds=d0[ok]
            ks=k[ok]
            cand.extend(ds[abs(ks/np.sqrt(ds*den)-r)<=tol+1e-14].tolist())
    all_d=np.unique(cand).astype(np.int64)
    possible=[]
    for a in range(n):
        d=all_d[((all_d+a*a)%n==0)&(((all_d+a*a)//n-a)%2==0)]
        possible.append(np.column_stack((a+0*d,d)))
    cand=np.vstack(possible)
    assert (tol+1e-14)*np.sqrt(cap*max(dx))<.5
    for r in values:
        keep=np.zeros(len(cand),bool)
        for start in range(0,len(cand),800):
            a,d=cand[start:start+800].T
            denom=np.sqrt(d[:,None]*dx)
            k=np.rint(r*denom).astype(np.int64)
            ok=(np.abs(r-k/denom)<=tol+1e-14)&((k+a[:,None]*sx)%n==0)
            keep[start:start+800]=ok.any(axis=1)
        cand=cand[keep]
        if len(cand)==0:
            return []
    return sorted(set(map(int,cand[:,1])))


def candidates(n,items,errors):
    assert errors.max()<TOL
    d=fast(items,n,TOL,7000000)
    assert [a for a in d if a<=100000]==parts.integer_screen(items,n,TOL,cap=100000)
    roots = [16474,32948] if n==17 else [30679]
    expected = sorted((v*m*m,v,m) for v in roots
                      for m in range(1,isqrt(7000000//v)+1))
    assert d==[a for a,_,_ in expected]
    return expected


def upper_age(n,definition):
    # At most one actual visit per member of the clinical block.
    if definition=="baseline":
        return sqrt(V19)
    if definition=="pooled_intervals":
        # Last possible visit after one or two intervals x and y with
        # (x+y)^2 <= 2(x^2+y^2). Other visits and missing intervals only relax.
        return sqrt(V19)+sqrt(2*(34*13.5**2+33*4.85**2))/12
    if definition=="person_means":
        return sqrt(V19)+sqrt(4*(17*13.5**2+16*4.85**2))/12
    raise ValueError(definition)


def summary_upper(n,allowed):
    for units in [1,10,12]:
        for definition in ["baseline","pooled_intervals","person_means"]:
            for err in [0,.5]:
                bound=(units*upper_age(n,definition)+sqrt(n)*err)**2
                limit=n*bound
                assert limit<7000000
                eligible=[d for d,_,_ in allowed if d<=limit+1e-6]
                yield dict(rows=n,units_per_year=units,definition=definition,
                       error_in_units=err,SS_limit_years2=bound/(units**2),
                       D_limit=limit,count=len(eligible),minimum_D=min(eligible,default=None),
                       maximum_D=max(eligible,default=None))


def all_elapsed():
    # P34's uncentered upper bounds on the norm of elapsed times across all
    # contributing case records, followed by refinements allowing centering.
    phi=(1+sqrt(5))/2
    vi=34*13.5**2+33*4.85**2
    vm=17*13.5**2+16*4.85**2
    yield "pooled_intervals",phi*sqrt(vi)/12
    yield "person_means",sqrt(8*vm)/12
    bounds=[]
    for k in range(18):
        # k of 17 have two return visits. Consider the complete set of visits.
        v=17+4*k-(17+2*k)**2/(36+k)
        bounds.append((13.5*sqrt(v)+phi*sqrt(16+k)*4.85)/12)
    yield "pooled_intervals_centered",max(bounds)
    # With person-specific mean interval m_i, each elapsed time is m_i times
    # a factor in [0,2]. The latter has centered SS <= number of records.
    yield "person_means_centered",(13.5*sqrt(53)+sqrt(8*16)*4.85)/12


def conditional_lower(allowed):
    for timing,E in all_elapsed():
        for err in [0,.5]:
            # P32 H is assumed in whole months. Err is in months.
            Vc=(sqrt(V12)+sqrt(11)*err/12)**2
            Wbase=max(0,sqrt(W-Vc)-E-sqrt(48)*err/12)**2
            for same in [False,True]:
                # If the 17 who contribute item information are all and only
                # the 17 followed people, repetition spread constrains V17.
                V17=max(0,(19*Wbase-23*V19)/34) if same else 0
                for units in [1,10,12]:
                    # Here the item covariate uses its own integer units.
                    lower=max(0,sqrt(V17)-sqrt(17)*err/units)**2
                    upper=(sqrt(V19)+sqrt(17)*err/units)**2
                    ok=[(v,m) for d,v,m in allowed if
                           lower-1e-8<=d/(17*units**2)<=upper+1e-8]
                    def ms(v):
                        return " ".join(str(m) for x,m in ok if x==v)
                    yield dict(definition=timing,elapsed_maximum_norm_years=E,
                       same_17_followed=same,error_in_own_units=err,
                       clinical_units_per_year=units,baseline_SS_min_years2=V17,
                       fitted_clinical_SS_min_years2=lower,fitted_clinical_SS_max_years2=upper,
                       count=len(ok),multipliers_16474=ms(16474),multipliers_32948=ms(32948))


def main(path,out):
    out.mkdir(exist_ok=True,parents=True)
    def save(rows,name):
        pd.DataFrame(rows).to_csv(out/(name+".csv"),index=False,float_format="%.14g")
    upper=[]
    screen=[]
    for n,(items,err) in zip([17,16],get_items(path)):
        allowed=candidates(n,items,err)
        print(n,"observations, max loading uncertainty",err.max(),"solutions",len(allowed))
        screen.extend(dict(n=n,root=v,multiplier=m,D=d,max_loading_error=err.max())
                      for d,v,m in allowed)
        upper.extend(summary_upper(n,allowed))
        if n==17:
            save(list(conditional_lower(allowed)),"conditional_lower")
    save(screen,"integer_candidates")
    save(upper,"upper_limits")


if __name__=="__main__":
    main(sys.argv[1],Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).with_name("results"))
