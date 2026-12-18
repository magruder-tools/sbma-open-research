#!/usr/bin/env python3
"""G10. Read only interval metadata in three public, pinned annotation catalogs.

Usage: python3 catalogs.py [directory-containing-cached-inputs]
With no directory the three small public GETs are made in memory.
"""
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import re
import sys
from urllib.request import urlopen


def get(name):
    with Path(__file__).with_name('sources.tsv').open() as f:
        spec = next(s for s in csv.DictReader(f, delimiter='\t') if s['file']==name)
    if len(sys.argv) > 1:
        raw = (Path(sys.argv[1])/name).read_bytes()
    else:
        with urlopen(spec['url'], timeout=60) as response:
            raw = response.read()
    if hashlib.sha256(raw).hexdigest() != spec['sha256']:
        raise ValueError('Unexpected digest for '+name)
    return raw


def annotations(name):
    loci = {}
    for row in json.loads(get(name)):
        ref = row['ReferenceRegion']
        if isinstance(ref, str):
            chrom, left, right = re.split('[:-]', ref)
            loci[row['LocusId']] = ('chr'+chrom, int(left), int(right))
    return loci


def scan():
    regions = annotations('eh4_cat')
    ar = regions['AR']
    assert ar == annotations('eh5_cat')['AR'] == ('chrX',67545316,67545385)
    print('G10  EH v4.0.2 and v5.0.0 AR, 0-based half-open', ar, (ar[2]-ar[1])//3)
    print('Tang et al. Table 1, inclusive', (67545383-67545318+1)//3)
    # Ignore all annotations other than primary interval and period.
    by_chrom = {}
    near = {}
    for locus, (chrom, a, b) in regions.items():
        by_chrom.setdefault(chrom, []).append((locus,a,b))
        near[locus] = (float('inf'),)
    nx = 0
    flanks = []
    with gzip.GzipFile(fileobj=io.BytesIO(get('gangv13.bed.gz'))) as fp:
        for nr, line in enumerate(fp, 1):
            col = line.split(maxsplit=4)
            chrom = col[0].decode()
            u,v,k = map(int, col[1:4])
            nx += chrom == 'chrX'
            for locus, a, b in by_chrom.get(chrom, ()):
                # Distances in bp between 0-based [a,b) and 1-based [u,v].
                # Zero includes touching endpoints. Tolerance checks are conservative.
                distance = max(a-v, u-1-b, 0)
                near[locus] = min(near[locus], (distance, nr, u, v, k))
                if locus == 'AR' and distance < 3000:
                    flanks.append((nr,u,v,k))
    print('v13 total, chrX', nr,nx)
    print('v13 near AR, row / start / end / period', flanks)
    assert (nr,nx)==(832380,41930)
    for tol in (0,1,1000):
        absent = sorted(g for g in regions if near[g][0]>tol)
        print('No match within',tol,'bp, of',len(regions),len(absent),','.join(absent))
    for gene in ('AR','FMR1','DMPK','ATXN2'):
        print(gene, 'EH4 region', regions[gene], 'nearest distance, row, start, end, period',near[gene])
    assert near['AR'][0] > 1000
    for g in ('DMPK','FMR1'):
        assert (regions[g][1]+1, regions[g][2]) == near[g][2:4]


if __name__ == '__main__':
    scan()
