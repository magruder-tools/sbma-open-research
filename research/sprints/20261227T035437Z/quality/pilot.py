"""Verify two tables and the clinical supplement. No individual-level inputs needed.

Usage: python pilot.py [directory]. Put the three downloaded files in directory.
Requires Python 3.10+ and openpyxl. Use the source filenames below.
"""
import hashlib
import sys
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path
from collections import defaultdict

import openpyxl

SOURCES = {
    'ENE-32-e70457-s001.docx': '92431ffb459088b43bf33be30e3876732f3b3d764d85f6e1dce1fb33140b5236',
    'jci.insight.203215.sdt4.xlsx': '7d793a60bae37003b845b197c8b1d0c4135cef53e298c888a86fccc99bd2224e',
    'jci.insight.176383.sdval.xlsx': 'd79e58a2ffc8ff023d63e66ed729ce14a53f61b1be2b957f7f29100878ac7703',
}
LABS = set(('ALT AST CK Cholesterol Creatinine FFA Free_Testosterone GGT GH '
            'Glucose IGF1 Insulin Testosterone Triglycerides').split())


def clinical(p):
    with zipfile.ZipFile(p) as z:
        body = ET.fromstring(z.read('word/document.xml')).find('{*}body')
    tabs = body.findall('{*}tbl')
    assert len(tabs) == 6
    rows = [[' '.join(''.join(td.itertext()).split()) for td in tr.findall('{*}tc')]
            for tr in tabs[3].findall('{*}tr')]
    assert rows[1][:3] == ['Patients with fragility fracture', '27 (25 %)', '2 (10 %)']
    assert rows[3][:3] == ['Total number of fragility fractures', '38', '2']
    # Source Table 2 and Fig 3A / text read separately.
    print('SBMA, controls. Implied overlap if the overall count is a union:',
          20+27-42, 1+2-3, 'SBMA events:', 29+38)


def muscle(p):
    w = openpyxl.load_workbook(p, read_only=True, data_only=True)
    assert w.sheetnames == ['AR113Q vs. WT', 'ASO vs. vehicle']
    for sheet, loc in zip(w, [1216, 8894]):
        rows = iter(sheet.values)
        assert next(rows)[1:8] == ('gene', 'baseMean', 'log2FoldChange', 'lfcSE', 'stat', 'pvalue', 'padj')
        results = [(i, x[3], x[4], x[7]) for i, x in enumerate(rows, 2) if x[1] == 'Eda2r']
        assert len(results) == 1 and results[0][0] == loc
        print('Eda2r', sheet.title, 'row, log2FC, SE, adjusted P', *results[0])
    w.close()


def blood(p):
    w = openpyxl.load_workbook(p, read_only=True, data_only=True)
    rows = iter(w['Fig2 B.D+Fig3'].values)
    next(rows)
    assert next(rows) == ('Protein', 'Study', 'Log2FoldChange', 'se', 't', 'P', 'padj', 'AboveLOD')
    sites = defaultdict(dict)
    for name, site, fc, _, _, _, padj, pct in rows:
        assert name not in sites[site]
        sites[site][name] = fc, padj, pct
    w.close()
    nih, ucl = sites['NIH'], sites['UCL']
    assert len(nih) == 2939 and len(ucl) == 2923 and set(sites) == {'NIH', 'UCL'}
    assert set(nih)-set(ucl) == LABS.union({'ARHGAP25', 'SMAD1'})
    print('Significant labs:', sorted(k for k in LABS if nih[k][1] < .05 and nih[k][2] > 50))
    previous = None
    for label, allow in [('>50', lambda x: x > 50), ('>=50', lambda x: x >= 50),
                         ('none', lambda x: True)]:
        def select(d):
            return {k for k, (fc, q, pct) in d.items() if k not in LABS and q < .05 and allow(pct)}
        a, b = select(nih), select(ucl)
        both = a & b
        same = {k for k in both if nih[k][0] * ucl[k][0] > 0}
        other = {k for k in both if nih[k][0] * ucl[k][0] < 0}
        assert both == same | other
        print(label, 'NIH, UCL, both, same sign, opposite', len(a), len(b), len(both),
              len(same), len(other))
        if previous is not None:
            print('Added:', sorted(both - previous))
        previous = both


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Please run without -O to check inputs')
    folder = Path(sys.argv[1]) if len(sys.argv) > 1 else Path('.')
    for (file, digest), check in zip(SOURCES.items(), [clinical, muscle, blood]):
        source = folder / file
        if hashlib.sha256(source.read_bytes()).hexdigest() != digest:
            raise ValueError(f'Inspect revised source before use: {source}')
        check(source)
