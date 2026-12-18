"""T01 / T05. Reconstruct reliability of one test and two-test averages.
Offline: python3 reproduce.py (SciPy). Published tables are checked separately.
"""
import csv
from itertools import product
from math import sqrt
from pathlib import Path
from scipy.stats import f, t, chi2

HERE = Path(__file__).resolve().parent
TYPES = ('absolute_single', 'absolute_average', 'consistency_single', 'consistency_average')
NORMAL_FACTOR = 1.96*sqrt(2)


def output(name, data):
    with (HERE/name).open('w', encoding='utf8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=data[0].keys(), lineterminator='\n')
        writer.writeheader()
        for row in data:
            writer.writerow({k: f'{v:.6f}' if isinstance(v, float) else v for k, v in row.items()})


def average_two(r):
    return 2*r/(1+r)


def reliability(n, v, d, s):
    # v = s1^2+s2^2, d = mean day 2 minus day 1, s = SD of differences
    e = s*s/2
    b = v - e
    j = n*d*d/2
    a1 = (b-e)/(b+e+2*(j-e)/n)
    a2 = (b-e)/(b+(j-e)/n)
    c1 = (b-e)/(b+e)
    c2 = (b-e)/b
    assert abs(a1-(v-s*s)/(v+d*d-s*s/n)) < 1e-12
    assert abs(a2-average_two(a1)) < 1e-12
    assert abs(c2-average_two(c1)) < 1e-12
    return (a1, a2, c1, c2)


def pooled(n, v, d):
    # SD of the 2n distances stacked, descriptive only.
    return sqrt(((n-1)*v + n*d*d/2)/(2*n-1))


def limits(n, v, d, s, r):
    # Auxiliary check. Approximate absolute-agreement F interval using
    # Satterthwaite denominator df (see references in README).
    e, b, j = s*s/2, v-s*s/2, n*d*d/2
    x, y = 2*r*j, e*(n*(1+r)-2*r)
    df = (x+y)**2/(x*x+y*y/(n-1))
    high, low = f.ppf(.975, n-1, df), f.ppf(.025, n-1, df)
    def endpoint(k):
        return float(n*(b-k*e)/(n*b+k*(2*j+(n-2)*e)))
    return endpoint(high), endpoint(low)


def grid(a, b):
    # Stay strictly inside decimal rounding intervals.
    return [a+(b-a)*(i+.001)/10.002 for i in range(11)]


def rounding_check(row, n, s):
    """Seek witnesses for candidate implementations. A miss is not a proof.
    Variance sum and difference mean can move independently within the
    displayed ranges. This check concerns continuous aggregate summaries.
    """
    found = [None]*4
    mdd_unrounded = [False]*4
    mdd_other_sd = [False]*4
    for v, d, sd in product(grid(row['variance_lo'], row['variance_hi']),
                            grid(row['delta_min'], row['delta_max']),
                            grid(s-.05, s+.05)):
        sigma = pooled(n, v, d)
        def match(r, scale):
            sem = scale*sqrt(1-r)
            return (abs(r-row['icc']) <= .0050000001 and
                    abs(sem-row['sem']) < .05 and
                    abs(NORMAL_FACTOR*sem-row['mdd']) < .05)
        for i, value in enumerate(reliability(n, v, d, sd)):
            intermediate = round(value, 3)
            if found[i] is None and match(intermediate, sigma):
                found[i] = (v, d, sd, intermediate, sigma)
            if match(value, sigma):
                mdd_unrounded[i] = True
            if match(intermediate, sqrt(v/2)):
                mdd_other_sd[i] = True
    return found, mdd_unrounded, mdd_other_sd


def main():
    with (HERE/'moments.csv').open(encoding='utf8', newline='') as fp:
        raw = list(csv.DictReader(fp))
    assert len(raw) == 16
    fit, checks, sbma, examples = [], [], [], []
    for rec in raw:
        group = rec['group']
        r = {k: float(x) for k, x in rec.items() if k != 'group'}
        minutes, n = int(r['minutes']), int(r['n'])
        v, d, s = r['variance_sum'], r['delta'], r['delta_sd']
        pooled_sd = pooled(n, v, d)
        iccs = reliability(n, v, d, s)
        lo, hi = limits(n, v, d, s, iccs[0])
        result = dict(group=group, minutes=minutes, printed=r['icc'],
                      **dict(zip(TYPES, iccs)), single_lower=lo, single_upper=hi,
                      average_lower=average_two(lo), average_upper=average_two(hi),
                      pooled_sd=pooled_sd, printed_mdd_m=r['mdd'],
                      single_mdd_m=NORMAL_FACTOR*pooled_sd*sqrt(1-iccs[0]),
                      average_mdd_m=NORMAL_FACTOR*pooled_sd*sqrt(1-iccs[1]))
        fit.append(result)
        within, full_precision, rms = rounding_check(r, n, s)
        for i, value in enumerate(iccs):
            # All ICCs here increase with variance_sum, decrease with SD of
            # differences, and are nonincreasing in |d| for absolute agreement.
            dists = [abs(r['delta_min']), abs(r['delta_max'])]
            assert r['delta_min']*r['delta_max'] > 0
            vmin = reliability(n, r['variance_lo'], max(dists), s+.05)[i]
            vmax = reliability(n, r['variance_hi'], min(dists), s-.05)[i]
            checks.append(dict(group=group, minutes=minutes, formula=TYPES[i],
                               center_match=int(abs(value-r['icc']) <= .005),
                               icc_min=vmin, icc_max=vmax,
                               direct_rounding_compatible=int(vmin <= r['icc']+.005 and vmax >= r['icc']-.005),
                               joint_pooled_3dec=int(within[i] is not None),
                               joint_pooled_full=int(full_precision[i]),
                               joint_rms_3dec=int(rms[i])))
            if within[i] is not None:
                z, m, q, rounded, sigma = within[i]
                sem = sigma*sqrt(1-rounded)
                examples.append(dict(group=group, minutes=minutes, formula=TYPES[i],
                                     variance_sum=z, mean_delta=m, sd_delta=q, icc_used=rounded,
                                     pooled_sd=sigma, sem=sem, mdd=NORMAL_FACTOR*sem))
        if group != 'SBMA':
            continue
        q = float(t.ppf(.975, n-1))
        radius = q*s/sqrt(n)
        prediction = q*s*sqrt(1+1/n)
        p = float(2*t.sf(abs(d)*sqrt(n)/s, n-1))
        sbma.append(dict(minutes=minutes, mean_delta_m=d, sd_delta_m=s,
                         t_two_sided=p, mean_low=d-radius, mean_high=d+radius,
                         sd_low=s*sqrt((n-1)/chi2.ppf(.975, n-1)),
                         sd_high=s*sqrt((n-1)/chi2.ppf(.025, n-1)),
                         symmetric_halfwidth=1.96*s, loa_low=d-1.96*s, loa_high=d+1.96*s,
                         prediction_low=d-prediction, prediction_high=d+prediction))
    ci_check = []
    for sub in ['SBMA', 'other']:
        for typ in ['single', 'average']:
            pairs = [(i, r) for i, r in zip(raw, fit)
                     if (i['group'] == 'SBMA') == (sub == 'SBMA')]
            for tol in [.005, .01]:
                counts = {k: sum(abs(float(i[k])-result[typ+'_'+k]) <= tol
                                 for i, result in pairs) for k in ['lower', 'upper']}
                ci_check.append(dict(subset=sub, unit=typ, rows=len(pairs), tolerance=tol,
                                     lower_matching=counts['lower'], upper_matching=counts['upper']))
    output('interval_counts.csv', ci_check)
    output('icc.csv', fit)
    output('sensitivity.csv', checks)
    output('compatibility_examples.csv', examples)
    output('sbma.csv', sbma)
    keys = ('center_match', 'direct_rounding_compatible', 'joint_pooled_3dec',
            'joint_pooled_full', 'joint_rms_3dec')
    totals = []
    for typ in TYPES:
        for subset in ['SBMA', 'other']:
            rows = [x for x in checks if x['formula'] == typ and
                    (x['group'] == 'SBMA') == (subset == 'SBMA')]
            totals.append(dict(formula=typ, subset=subset, rows=len(rows),
                               **{k: sum(x[k] for x in rows) for k in keys}))
    output('model_counts.csv', totals)
    assert totals[3]['center_match'] > totals[1]['center_match']
    assert totals[2]['joint_pooled_3dec'] == 2
    assert totals[0]['joint_pooled_3dec'] == 0
    print('16 diagnosis-test combinations, 4 ICC formulas. See model_counts.csv.')


if __name__ == '__main__':
    main()
