#!/usr/bin/env python3
"""Public aggregate SBMA survey arithmetic. No simulated patient records."""
from pathlib import Path
import csv
from fractions import Fraction as F

ROOT = Path(__file__).resolve().parent

def load(name):
    with (ROOT / name).open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))

def write(name, rows):
    with (ROOT / name).open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerows(rows)

def pct(x):
    return f"{100 * float(x):.6f}"

def summarize(frame,n,v,h,o):
    assert 0 <= h + o <= v <= n
    missing=n-h-o
    return (frame,n,v,h,o,missing,pct(F(v,n)),pct(F(h,h+o)),pct(F(h,n)),pct(F(n-o,n)))

def rounding_candidates(cap, displayed):
    # Conservative closed interval at half a percentage unit in the final shown digit.
    # Thus both midpoint conventions are admitted.
    digits=len(displayed.partition(".")[2])
    center=F(displayed)/100
    tol=F(1,2*100*10**digits)
    return [(n,k) for n in range(1,cap+1) for k in range(n+1)
            if center-tol<=F(k,n)<=center+tol]

def threshold(displayed):
    digits=len(displayed.partition(".")[2])
    c=F(displayed)/100
    tol=F(1,2*100*10**digits)
    return c-tol,c+tol

def inv_values(r):
    return tuple(int(r[x]) for x in ("operational_invitation_denominator","valid_responses","classified_high","classified_other"))

def main():
    rows=load("invitation_inputs.csv")
    j,i=map(inv_values,rows)
    n_j,v_j,h_j,o_j=j
    n_i,v_i,h_i,o_i=i
    total=tuple(x+y for x,y in zip(j,i))
    output=[("frame","operational_n","valid_n","high_n","other_n","unknown_status_n","valid_response_pct","classified_respondent_high_pct","frame_high_lower_pct","frame_high_upper_pct")]
    for row,vals in zip(rows,(j,i)):
        output.append(summarize(row["frame"],*vals))
    output.append(summarize("Combined_invitation_records",*total))
    write("invitation_bounds.csv",output)
    m_j=n_j-h_j-o_j
    m_i=n_i-h_i-o_i
    diff_lo=F(h_j,n_j)-F(n_i-o_i,n_i)
    diff_hi=F(n_j-o_j,n_j)-F(h_i,n_i)
    # Assumes same hypothetical high-classified fraction q among unknown-status records
    # in both invitation frames; this is a continuous scenario, not an imputation.
    q=(F(h_j,n_j)-F(h_i,n_i))/(F(m_i,n_i)-F(m_j,n_j))
    assert F(h_j,n_j)+q*F(m_j,n_j)==F(h_i,n_i)+q*F(m_i,n_i)
    write("difference_bounds.csv",[
        ("comparison","lower_difference_pp","upper_difference_pp","equal_unknown_fraction_tie_pct"),
        ("Japan_minus_international",pct(diff_lo),pct(diff_hi),pct(q)),
    ])
    item_out=[("item","high_compatible_pairs","other_compatible_pairs","candidate_combinations","compatible_overall_combinations","max_compatible_item_n","min_missing_if_compatible","nearest_below_pct","nearest_above_pct")]
    solutions=[("item","high_item_n","high_yes","other_item_n","other_yes","unclassified_item_n","unclassified_yes","pooled_item_n","pooled_yes","pooled_pct")]
    for r in load("item_inputs.csv"):
        valid,hcap,ocap=map(int,(r["valid_japan"],r["high_cap"],r["other_cap"]))
        ucap=valid-hcap-ocap
        assert ucap==1
        h=rounding_candidates(hcap,r["high_reported_pct"])
        o=rounding_candidates(ocap,r["other_reported_pct"])
        lo,hi=threshold(r["overall_reported_pct"])
        mid=F(r["overall_reported_pct"])/100
        all_combinations=[]
        feasible=[]
        for nh,kh in h:
            for no,ko in o:
                for nu in range(ucap+1):
                    for ku in range(nu+1):
                        n=nh+no+nu
                        k=kh+ko+ku
                        p=F(k,n)
                        tup=(nh,kh,no,ko,nu,ku,n,k,p)
                        all_combinations.append(tup)
                        if lo<=p<=hi:
                            feasible.append(tup)
                            solutions.append((r["item"],*tup[:-1],pct(p)))
        max_n=max((x[6] for x in feasible),default=None)
        below=max((x[-1] for x in all_combinations if x[-1]<=mid),default=None)
        above=min((x[-1] for x in all_combinations if x[-1]>=mid),default=None)
        item_out.append((r["item"],len(h),len(o),len(all_combinations),len(feasible),
                         max_n if max_n is not None else "",valid-max_n if max_n is not None else "",
                         pct(below) if below is not None else "",pct(above) if above is not None else ""))
    write("item_compatibility.csv",item_out)
    write("item_solutions.csv",solutions)
    assert item_out[1][4:7]==(77,219,79)
    assert item_out[2][4]==0
    print("All invitation and item-denominator arithmetic checks passed.")
    print("Japan-minus-international invitation-frame difference:",pct(diff_lo),pct(diff_hi),"percentage points")
    print("Common unknown-fraction tie scenario:",pct(q),"%")
    for row in item_out[1:]:
        print(*row,sep=" | ")

if __name__=="__main__":
    main()
