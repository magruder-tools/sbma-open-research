"""Read-only repeat of two descriptive normalizations for ME-01, ME-02 and the workbook lookup."""
import csv, gzip, math, statistics as st, sys, hashlib, re, itertools, json
from pathlib import Path


def pinned(p, h):
    if hashlib.sha256(p.read_bytes()).hexdigest() != h:
        raise ValueError('Review changed input before using ' + p.name)


def compute(d):
    import openpyxl
    counts = d / 'GSE305395_07587-ZY_gene_expected_count.csv.gz'
    soft = d / 'GSE305395_family.soft.gz'
    book = d / 'jci.insight.203215.sdt4.xlsx'
    pinned(counts, '06a817a63978a221a7400816434c06f21a8918f6ee0961e9003cdf483347ae55')
    pinned(soft, 'd6855e1cdb9ea75f2863a04b69a57dfb62671ec6ab3aca2319bf4af6ad0c2fec')
    pinned(book, '7d793a60bae37003b845b197c8b1d0c4135cef53e298c888a86fccc99bd2224e')

    # Match sample labels to count columns before forming any contrasts.
    samples = {}
    for s in gzip.open(soft, 'rt').read().split('^SAMPLE = ')[1:]:
        label = re.search('!Sample_title = (.*)', s)[1].strip()
        if not label.startswith('52w-'):
            continue
        key = re.search('!Sample_description = (.*)', s)[1].strip()
        samples[key.removeprefix('Library name: ')] = re.sub('[1-4]$', '', label[4:])
    cols = sorted(samples)
    if [samples[x] for x in cols] != ['WT'] * 4 + ['AR113Q'] * 4 + ['ASO'] * 4:
        raise ValueError(samples)
    genes = ['Ar', 'Eda2r', 'Nfkb2', 'Relb', 'Map3k14', 'Trim63', 'Fbxo32']
    allrows = []
    found = {}
    with gzip.open(counts, 'rt') as f:
        for r in csv.DictReader(f):
            x = [float(r[k]) for k in cols]
            if not all((math.isfinite(q) and q >= 0 for q in x)):
                raise ValueError('counts')
            allrows.append(x)
            g = r['external_gene_name']
            if g in genes:
                if g in found:
                    raise ValueError('nonunique gene')
                found[g] = x

    # CPM uses all rows. Geometric reference means require positive counts in all 12 samples.
    totals = [sum(x) / 1000000.0 for x in zip(*allrows)]
    ratios = [[v / st.geometric_mean(x) for v in x] for x in allrows if min(x) > 0]
    med = [st.median(x) for x in zip(*ratios)]
    norm = []
    for method, factors in [('CPM', totals), ('median_ratio', med)]:
        for g in genes:
            v = [x / y for x, y in zip(found[g], factors)]
            for a, b in [(1, 0), (2, 1), (2, 0)]:
                x, y = (v[4 * a:4 * a + 4], v[4 * b:4 * b + 4])
                changes = [st.mean(xx) / st.mean(yy) for xx, yy in itertools.product(
                    itertools.combinations(x, 3), itertools.combinations(y, 3)
                )]
                norm.append(dict(
                    gene=g, method=method,
                    contrast=samples[cols[4 * a]] + '/' + samples[cols[4 * b]],
                    ratio=round(st.mean(x) / st.mean(y), 7),
                    omit_one_per_group_range=[round(min(changes), 7), round(max(changes), 7)]
                ))

    # Read the published estimates separately from descriptive ratios.
    wb = openpyxl.load_workbook(book, read_only=True, data_only=True)
    matches = []
    for sheet in wb:
        it = sheet.values
        head = list(next(it))
        for n, row in enumerate(it, 2):
            r = dict(zip(head, row))
            if r.get('gene') in genes:
                matches.append(dict(
                    sheet=sheet.title, row=n, gene=r['gene'],
                    log2FC=r['log2FoldChange'], adjusted_p=r['padj']
                ))
    if len(norm) != 42 or len(matches) != 14:
        raise ValueError('Unexpected coverage')
    return dict(
        ids=['ME-01', 'ME-02'], matrix_genes=len(allrows), all_positive=len(ratios),
        group_size=4, fold_changes=norm, author_table_4=matches
    )


if __name__ == '__main__':
    if len(sys.argv) != 2:
        sys.exit("Usage: python recheck_counts.py /path/to/downloads")
    print(json.dumps(compute(Path(sys.argv[1])), indent=2))
