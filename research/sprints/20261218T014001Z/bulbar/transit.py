#!/usr/bin/env python3
"""W01b/W04. Read the cited public XML in memory. Emit aggregate results only."""
import hashlib
import itertools
import statistics
import sys
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13855167.1/PMC13855167.1.xml?md5=f0d383f3696df682da5322a510ebd86c"
SHA256 = "30d42424f3ed3add95c88e3a451f1b44fe65717f47d916eee10228f9ed2c6c46"


def read_public_table():
    raw = Path(sys.argv[1]).read_bytes() if len(sys.argv) > 1 else urllib.request.urlopen(URL, timeout=40).read()
    if hashlib.sha256(raw).hexdigest() != SHA256:
        raise ValueError("Different version of the cited article. Verify the table and parser before rerunning.")
    rows = ET.fromstring(raw).findall(".//table-wrap[@id='t004']//tr")
    table = {}
    for row in rows:
        name, *data = ["".join(c.itertext()).strip() for c in row]
        if name in {"Upper", "Middle", "Lower", "Age", "Esophageal residue", "PAS"}:
            assert name not in table and len(data) == 8
            table[name] = tuple(map(float, data))
    assert len(table) == 6
    return table


def ranks(values):
    return [sum((v < x) + (v == x) * 0.5 for v in values) + 0.5 for x in values]


def auc(scores, severe):
    cases = [x for x, s in zip(scores, severe) if s]
    others = [x for x, s in zip(scores, severe) if not s]
    return sum((a > b) + 0.5 * (a == b) for a in cases for b in others) / (len(cases) * len(others))


def wilson(k, n):
    z = statistics.NormalDist().inv_cdf(.975)
    d = n + z**2
    center = (k + .5 * z**2) / d
    half = z * (k * (n-k)/n + z**2/4)**.5 / d
    return f"{k}/{n} ({max(0,center-half):.3f} to {min(1,center+half):.3f})"


def drop(xs, i):
    return xs[:i] + xs[i+1:]


def main():
    table = read_public_table()
    g = table["Esophageal residue"]
    p = table["PAS"]
    assert len(g) == 8 and sum(t == 1 for t in p) == 5 and sum(x == 3 for x in g) == 4
    print("W01b | Wilson 95% for PAS 1 records, illustrative only")
    for cutoff in (2,3):
        affected = sum(t == 1 and r >= cutoff for t,r in zip(p,g))
        print(f"Residue grade >= {cutoff}", wilson(affected,p.count(1)))
    s = tuple(y == 3 for y in g)
    perms = list(set(itertools.permutations(s)))
    assert len(perms) == 70
    regions = ["Middle", "Upper", "Lower"]
    max_abs = [max(abs(auc(table[region], b) - .5) for region in regions) for b in perms]
    print("W04 | Severe (grade 3) vs grades 1-2. Two-sided absolute-distance permutation tests.")
    print("Region AUC   leave-one-out    rank-r(grade)   p(AUC)  p(max 3 CT regions)")
    for region in regions + ["Age"]:
        x = table[region]
        a = auc(x, s)
        # Independent Mann-Whitney rank sum identity, including ties.
        u = sum(v for v,k in zip(ranks(x),s) if k) - sum(s)*(sum(s)+1)/2
        assert u == a * sum(s) * (len(s)-sum(s))
        one_out = [auc(drop(x, i), drop(s, i)) for i in range(len(x))]
        r = statistics.correlation(ranks(g), ranks(x))
        p_single = sum(abs(auc(x, b)-.5) >= abs(a-.5) for b in perms)
        p_max = sum(m >= abs(a-.5) for m in max_abs)
        p_max_text = f"{p_max}/70" if region in regions else "—"
        print(f"{region} {a:.4f}   {min(one_out):.4f}..{max(one_out):.4f}    {r:.4f}   {p_single}/70    {p_max_text}")


if __name__ == "__main__":
    main()
