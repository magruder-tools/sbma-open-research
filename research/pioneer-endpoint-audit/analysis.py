"""Reproduce post hoc unadjusted summary-statistic contrasts for PIONEER KD.

Requires Python 3 and SciPy. Run from any directory:
  python analysis.py
  python analysis.py --source-json NCT06411912.json
Second form additionally verifies every source value against the registry API file.
"""
import argparse
import csv
import hashlib
import json
from itertools import product
from pathlib import Path
from math import sqrt, isclose
from scipy.stats import t, ttest_ind_from_stats

HERE = Path(__file__).resolve().parent
SNAPSHOT_SHA256 = "a881a4335f338b68cef4ddd97a2c4e3c1ddced35295707a527f3c8e0d5874870"


def contrast(a, ap, na, p, pp, np, c):
    """Active - c*placebo, independent arm means with unequal variance."""
    estimate = a - c*p
    va = ap**2/na
    vp = (c*pp)**2/np
    se = sqrt(va+vp)
    df = (va+vp)**2/(va**2/(na-1)+vp**2/(np-1))
    critical = t.ppf(.975, df)
    lo, hi = estimate-critical*se, estimate+critical*se
    pval = 2*t.sf(abs(estimate/se), df)

    # Independent implementation cross-check: scale the placebo observations
    # by c and use SciPy's summary-statistic two-sample Welch test.
    check = ttest_ind_from_stats(a, ap, na, c*p, c*pp, np, equal_var=False)
    assert isclose(check.statistic, estimate/se, rel_tol=1e-12, abs_tol=1e-12)
    assert isclose(check.pvalue, pval, rel_tol=1e-12, abs_tol=1e-12)
    return estimate,se,df,lo,hi,pval


def verify_source(rows,json_path):
    raw = Path(json_path).read_bytes()
    print("Registry JSON SHA256:", hashlib.sha256(raw).hexdigest())
    if hashlib.sha256(raw).hexdigest() != SNAPSHOT_SHA256:
        print("Warning: different source snapshot; checking extracted values individually")
    record=json.loads(raw)
    assert record['protocolSection']['identificationModule']['nctId'] == 'NCT06411912'
    outcomes=record['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']
    for row in rows:
        o=outcomes[int(row['outcome_index'])]
        c=o['classes'][int(row['class_index'])]
        b=o['classes'][int(row['class_index'])-2]
        assert o['paramType']=='MEAN' and o['dispersionType']=='Standard Deviation'
        assert o['unitOfMeasure']==row['unit'] and o['type']==row['outcome_type']
        assert c['title']==row['source_class']
        group_name={g['id']:g['title'] for g in o['groups']}
        assert group_name=={'OG000':'Placebo','OG001':'NIDO-361'}
        den={x['groupId']:x['value'] for x in c['denoms'][0]['counts']}
        m={x['groupId']:x for x in c['categories'][0]['measurements']}
        bms={x['groupId']:x for x in b['categories'][0]['measurements']}
        for arm,gid in [('placebo','OG000'),('active','OG001')]:
            assert den[gid]==row[f'n_{arm}']
            assert m[gid]['value']==row[f'mean_{arm}']
            assert m[gid]['spread']==row[f'sd_{arm}']
            assert bms[gid]['value']==row[f'baseline_mean_{arm}']
    print('Exact source checks passed for all',len(rows),'rows')


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--source-json')
    args=parser.parse_args()
    rows=list(csv.DictReader((HERE/'source_values.csv').open()))
    if args.source_json:
        verify_source(rows,args.source_json)
    results=[]
    for row in rows:
        a,ap,na,p,pp,np=[float(row[k]) for k in ['mean_active','sd_active','n_active','mean_placebo','sd_placebo','n_placebo']]
        for c in ([1.,.5] if row['outcome_type']=='PRIMARY' else [1.]):
            est,se,df,lo,hi,pval=contrast(a,ap,na,p,pp,np,c)
            results.append(dict(endpoint=row['endpoint'],visit=row['visit'],placebo_multiplier=c,contrast='active-minus-placebo' if c==1 else 'active-minus-half-placebo',estimate=f'{est:.8f}',standard_error=f'{se:.8f}',welch_df=f'{df:.8f}',ci95_low=f'{lo:.8f}',ci95_high=f'{hi:.8f}',p_nominal_two_sided=f'{pval:.8f}'))
            print(f"{row['endpoint']:12s} c={c:.1f}: {est:+.5f} [{lo:+.5f}, {hi:+.5f}], p={pval:.6f}")
            if c==.5 or row['endpoint']=='m-SBMAFRS':
                # Precision implied by conventional rounding of published values:
                # MRI means and SDs to 4 places; m-SBMAFRS means to 1, SDs to 2.
                eps=[.00005]*4 if c==.5 else [.05,.005,.05,.005]
                corners=[]
                for signs in product((-1,1),repeat=4):
                    A,AP,P,PP=[v+s*e for v,s,e in zip([a,ap,p,pp],signs,eps)]
                    corners.append(contrast(A,AP,na,P,PP,np,c))
                print(f"  Upper CI over displayed-input rounding corners: {min(x[4] for x in corners):+.6f} to {max(x[4] for x in corners):+.6f}")
                print(f"  p over displayed-input rounding corners: {min(x[5] for x in corners):.6f} to {max(x[5] for x in corners):.6f}")
    with (HERE/'results.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=results[0]); w.writeheader(); w.writerows(results)
    print('All Welch statistics and two-sided p-values agree with scipy.stats.ttest_ind_from_stats.')

if __name__=='__main__':
    main()
