"""Apply exploratory scenarios to a public longitudinal workbook in memory.
The output contains only aggregate counts. Run reproduce.py first.
"""
import argparse
import csv
import hashlib
from io import BytesIO
from math import isclose
from pathlib import Path
from statistics import mean, stdev
from urllib.request import urlopen

from openpyxl import load_workbook

HERE = Path(__file__).resolve().parent
URL = ('https://journals.plos.org/digitalhealth/article/file?type=supplementary'
       '&id=info:doi/10.1371/journal.pdig.0001416.s001')
DIGEST = '47908daaac14c9ce687d44efbbfdeb5c2dda9d077beb8420fdbfe3ef1ebde1ee'


def read_scenario(file):
    with (HERE/file).open(encoding='utf8', newline='') as fp:
        return next(r for r in csv.DictReader(fp)
                    if r['minutes'] == '6' and r.get('group', 'SBMA') == 'SBMA')


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--workbook', type=Path, help='Use a local copy of the source workbook')
    args = parser.parse_args()
    if args.workbook:
        raw = args.workbook.read_bytes()
    else:
        with urlopen(URL, timeout=60) as response:
            raw = response.read()
    if hashlib.sha256(raw).hexdigest() != DIGEST:
        raise ValueError('Workbook has changed. Check columns and methods before using it.')
    sheet = load_workbook(BytesIO(raw), read_only=True, data_only=True)['Sheet1']
    assert 'Distance Walked' in sheet['AF1'].value and 'Walking' in sheet['G1'].value
    pairs = {}
    for cells in sheet.iter_rows(min_row=2, values_only=True):
        key, visit, score, distance = cells[0], cells[1], cells[6], cells[31]
        if isinstance(distance, (int, float)):
            assert visit not in pairs.setdefault(key, {})
            pairs[key][visit] = distance, score
    differences = [(v[3][0]-v[1][0], v[3][1]-v[1][1])
                   for v in pairs.values() if set(v) == {1, 2, 3}]
    assert len(differences) == 9
    ds = [x for x, _ in differences]
    assert isclose(mean(ds), -15.222222, abs_tol=1e-5)
    assert isclose(stdev(ds), 60.412701, abs_tol=1e-5)
    icc = read_scenario('icc.csv')
    repeat = read_scenario('sbma.csv')
    cuts = {'printed_symmetric_MDD95': float(icc['printed_mdd_m']),
            'single_ICC_pooled_formula': float(icc['single_mdd_m']),
            'centered_agreement_halfwidth': float(repeat['symmetric_halfwidth']),
            'bias_aware_lower_agreement_limit': -float(repeat['loa_low']),
            'new_pair_lower_prediction_limit': -float(repeat['prediction_low'])}
    with (HERE/'thresholds.csv').open('w', encoding='utf8', newline='') as out:
        writer = csv.writer(out, lineterminator='\n')
        writer.writerow(['scenario', 'decline_m', 'three_visit_n',
                         'crossed_decline', 'crossed_and_walking_item_worsened'])
        for name, limit in cuts.items():
            writer.writerow([name, limit, len(ds), sum(d <= -limit for d in ds),
                             sum(d <= -limit and g < 0 for d, g in differences)])
    print('Five aggregate sensitivity checks. See thresholds.csv.')


if __name__ == '__main__':
    main()
