"""T02. Python >=3.9 standard library. No clinical records.
Run offline: python3 reproduce.py
Compare tabulated PIONEER fields to the live API: python3 reproduce.py --check-source
Recreate the small aggregate input from the API: python3 reproduce.py --extract
"""
import csv
import json
import math
import sys
from pathlib import Path
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
SOURCE = 'https://clinicaltrials.gov/api/v2/studies/NCT06411912'
KEYS = {5: '2MWT', 6: '6MWT', 8: 'Non-Sedentary Behavior',
        9: '95th Percentile of 6-Minute Physical Activity Windows',
        10: 'Maximum Walking Bout Duration', 11: 'Peak 95th Percentile Cadence',
        12: 'Average Breathing Rate'}
# The n for each class differs from that of its outcome-level denominator.
def extract(raw):
    outcomes = raw['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']
    for num, key in KEYS.items():
        o = outcomes[num - 1]
        assert key in o['title'] and 'Change From Baseline' in o['title']
        assert o['paramType'] == 'MEAN' and o['dispersionType'] == 'Standard Deviation'
        if num >= 8:
            assert '16 hrs' in o['populationDescription'] and '15 valid days' in o['populationDescription']
        a, z = o['classes'][0], o['classes'][-1]
        assert 'Baseline' in a['title'] and '360' in z['title']
        def value(row, group, field):
            if field == 'n':
                data = row['denoms'][0]['counts']
                field = 'value'
            else:
                data = row['categories'][0]['measurements']
            hit = [d[field] for d in data if d['groupId'] == group]
            assert len(hit) == 1
            return hit[0]
        for g in o['groups']:
            key_id = g['id']
            d = dict(registry_outcome=str(num), endpoint=key,
                     units=o['unitOfMeasure'], arm=g['title'],
                     arm_n=value(o, key_id, 'n'))
            for prefix, cl in [('base', a), ('last', z)]:
                for f, name in [('n', 'n'), ('value', 'mean'), ('spread', 'sd')]:
                    d[prefix + '_' + name] = value(cl, key_id, f)
            yield d


def csv_out(file, rows):
    rows = list(rows)
    with (HERE / file).open('w', encoding='utf8', newline='') as fp:
        w = csv.DictWriter(fp, fieldnames=rows[0].keys(), lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def read(file):
    with (HERE / file).open(encoding='utf8', newline='') as fp:
        return list(csv.DictReader(fp))


# t = sqrt(df)*tan(theta). Integrate cos(theta)^(df-1) by recurrence.
def student975(df):
    def integral(x):
        a, b = x, math.sin(x)
        for k in range(2, df):
            a, b = b, (math.sin(x)*math.cos(x)**(k-1) + (k-1)*a)/k
        return b if df > 1 else a
    lo, hi = 0, math.pi/2
    target = .95 * integral(hi)
    for _ in range(65):
        mid = (lo + hi)/2
        if integral(mid) < target:
            lo = mid
        else:
            hi = mid
    return math.sqrt(df)*math.tan((lo + hi)/2)


def round6(x):
    return format(x, '.6f')


def half_step(x):
    return 0.5 * 10**(-len(x.split('.')[1]))


def numeric(r):
    return (int(r['base_n']), int(r['last_n']), float(r['base_mean']),
            float(r['base_sd']), float(r['last_mean']), float(r['last_sd']))


def analyze(data):
    assert abs(student975(12)-2.178812829)<1e-8
    assert abs(student975(24)-2.063898562)<1e-8
    parsed = {(int(r['registry_outcome']), r['arm']): r for r in data}
    assert len(parsed) == 14 and len(data) == 14
    summary, sensitivity = [], []
    for (num, arm), r in parsed.items():
        b, n, avg, sd, change, change_sd = numeric(r)
        N = int(r['arm_n'])
        assert 1 < n <= b <= N
        radius = student975(n-1)*change_sd/math.sqrt(n)
        summary.append(dict(registry_outcome=num, arm=arm, base_n=b, last_n=n,
                            no_base=N-b, base_minus_last=b-n,
                            fraction_with_last=round6(n/N),
                            standardized_change=round6(change/change_sd),
                            marginal95_low=round6(change-radius),
                            marginal95_high=round6(change+radius)))
        if num != 8:
            continue
        # Cauchy bound on paired-subset mean, tightened by nonnegativity.
        spread = sd*math.sqrt((b-1)*(b-n)/(b*n))
        lower, upper = max(0.0, avg-spread), min(avg+spread, avg*b/n)
        assert lower > 0 and change < 0
        # Ratio of aggregate means, if the observed duration is unnormalised.
        low = -change/upper
        high = -change/lower
        illustrative_minutes = 20*60
        assert illustrative_minutes*(1-high) >= 16*60
        # Missing-endpoint tipping calculation assumes every randomized
        # participant has a meaningful potential activity change.
        offset = -change * n / (N-n)
        sensitivity.append(dict(arm=arm, base_subset_lower=round6(lower),
                                base_subset_upper=round6(upper),
                                drop_fraction_low=round6(low),
                                drop_fraction_high=round6(high),
                                drop_minutes_from_20h_low=round6(illustrative_minutes*low),
                                drop_minutes_from_20h_high=round6(illustrative_minutes*high),
                                unobserved_mean_to_zero_full_change=round6(offset)))
    csv_out('margins.csv', summary)
    csv_out('wear_sensitivity.csv', sensitivity)

    checks = []
    for arm in ['Placebo', 'NIDO-361']:
        w = parsed[10, arm]
        t = parsed[8, arm]
        b, _, mw, sw, *_ = numeric(w)
        bt, _, mt, st, *_ = numeric(t)
        assert b == bt
        def second(m, s):
            return m*m + s*s*(b-1)/b
        # Conservative lower bound using extreme compatible inputs.
        mw0 = mw-half_step(w['base_mean'])
        mw1 = mw+half_step(w['base_mean'])
        sw0 = sw-half_step(w['base_sd'])
        mt1 = mt+half_step(t['base_mean'])
        st1 = st+half_step(t['base_sd'])
        minimum = second(mw0, sw0)-second(mt1, st1)
        assert minimum > 0 and sw0 > st1
        max_bound = second(mw0, sw0)/mw1
        # Also positive if the displayed SD uses divisor b.
        assert mw0**2+sw0**2 > mt1**2+st1**2
        checks.append(dict(arm=arm, base_n=b, mean_bout_minus_nonsedentary=round6(mw-mt),
                           bout_second=round6(second(mw, sw)),
                           nonsedentary_second=round6(second(mt, st)),
                           second_gap_min_rounding=round6(minimum),
                           maximum_lower_bound_rounding=round6(max_bound)))
    csv_out('nesting.csv', checks)
    counts = read('cohorts.csv')
    coverage = []
    for c in counts:
        screened, entered, completed, paired = [int(c[x]) for x in
            ['screened', 'entered', 'completed', 'activity_n']]
        if c['study'] == 'PIONEER':
            for k in [8, 9, 10, 11]:
                assert sum(int(r['base_n']) for (key, _), r in parsed.items() if k == key) == 27
                assert sum(int(r['last_n']) for (key, _), r in parsed.items() if k == key) == paired
            assert sum(int(r['arm_n']) for (key, _), r in parsed.items() if key == 8) == entered
            print('Unavailable before last comparison, conditional on paired changes:',
                  entered-27, 'of', entered-paired)
        else:
            assert paired == int(c['exercise_n']) + int(c['stretching_n'])
        coverage.append(dict(study=c['study'], paired_or_reported_n=paired,
                             fraction_entered=round6(paired/entered),
                             fraction_screened=round6(paired/screened),
                             completed=completed, completion_fraction=round6(completed/entered)))
    csv_out('coverage.csv', coverage)


if __name__ == '__main__':
    if '--extract' in sys.argv or '--check-source' in sys.argv:
        with urlopen(SOURCE, timeout=45) as response:
            current = list(extract(json.load(response)))
        if '--extract' in sys.argv:
            csv_out('pioneer.csv', current)
        if '--check-source' in sys.argv:
            assert current == read('pioneer.csv'), 'The registry has changed or extraction differs'
            print('Current registry inputs match.')
    analyze(read('pioneer.csv'))
