"""Optional source check. Read two publication pages in memory using pdftotext.
No PDF, figure, individual data or full reproduction of the source tables is saved.
"""
import argparse
import csv
import gzip
import hashlib
import io
import re
import subprocess
import urllib.request
import urllib.error
from pathlib import Path
from decimal import Decimal as D

HERE = Path(__file__).resolve().parent
PDF = 'https://medicaljournalssweden.se/jrm/article/download/10383/14103'
SOURCE_HASH = 'cfc8245b3c6fca29fed4a480fb2a42e7a5d5e5ed098b7647d36804480c722d32'
GROUPS = ['DM1', 'LGMD', 'SBMA', 'CMT', 'FSHD1', 'MM', 'IBM', 'BMD']


def rows(raw):
    def page(i, count):
        s = subprocess.run(['pdftotext', '-layout', '-f', str(i), '-l', str(i), '-', '-'],
                           input=raw, stdout=subprocess.PIPE, check=True).stdout.decode()
        for line in s.splitlines():
            head = line.strip().split()
            if len(head) < 2 or head[0] not in GROUPS or not head[1].isdigit():
                continue
            # Table I uses an en dash for negative differences.
            line = line.replace('–', '-' if i == 3 else ' ').replace('−', '-')
            vals = re.findall(r'-?\d+\.\d+', line)
            if len(vals) == 2*count:
                yield head[0], int(head[1]), list(map(D, vals))
    a, b = list(page(3, 7)), list(page(4, 7))
    assert [x[0] for x in a] == [x[0] for x in b] == GROUPS
    for (group, n, x), (group2, n2, y) in zip(a, b):
        assert (group, n) == (group2, n2)
        for length, offset in [(2, 0), (6, 7)]:
            m1, s1, m2, s2, delta, sd, _ = x[offset: offset+7]
            icc, low, high, sem, _, mdd, _ = y[offset: offset+7]
            tol = D('.05')
            assert abs(m2-m1-delta) <= 3*tol
            # The variance sum and its bounds are all that the ICC needs.
            yield dict(group=group, minutes=length, n=n,
                       variance_sum=s1*s1+s2*s2,
                       variance_lo=(s1-tol)**2+(s2-tol)**2,
                       variance_hi=(s1+tol)**2+(s2+tol)**2,
                       delta=delta, delta_min=max(delta-tol, m2-m1-2*tol),
                       delta_max=min(delta+tol, m2-m1+2*tol), delta_sd=sd,
                       icc=icc, lower=low, upper=high, sem=sem, mdd=mdd)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--pdf', type=Path, help='Local source PDF. Default downloads in memory.')
    parser.add_argument('--write', action='store_true', help='Regenerate aggregate inputs instead of checking them.')
    args = parser.parse_args()
    if args.pdf:
        raw = args.pdf.read_bytes()
    else:
        try:
            req = urllib.request.Request(PDF, headers={'Accept-Encoding': 'gzip'})
            with urllib.request.urlopen(req, timeout=60) as resp:
                raw = resp.read()
        except urllib.error.URLError:
            # Some publisher frontends intermittently fail on urllib.
            raw = subprocess.run(['curl', '--fail', '--location', '--silent',
                                  '--show-error', '--compressed', '--max-time', '60', PDF],
                                 capture_output=True, check=True).stdout
        if raw[:2] == b'\x1f\x8b':
            raw = gzip.decompress(raw)
    if hashlib.sha256(raw).hexdigest() != SOURCE_HASH:
        print('PDF file hash changed. Recheck the tables visually.')
    data = list(rows(raw))
    assert len(data) == 16
    fp = io.StringIO()
    writer = csv.DictWriter(fp, fieldnames=data[0].keys(), lineterminator='\n')
    writer.writeheader()
    writer.writerows(data)
    path = HERE/'moments.csv'
    if args.write:
        path.write_text(fp.getvalue(), encoding='utf-8')
    assert fp.getvalue() == path.read_text(encoding='utf-8')
    print('16 numerical inputs agree with pp. 364–365.')


if __name__ == '__main__':
    main()
