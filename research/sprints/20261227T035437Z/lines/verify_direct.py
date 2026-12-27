"""Independent scalar replay of the primary fixed list in the original data.
Reuses neither the vector analysis nor its group mapping/normalization functions.
Pass the checked cache prepared by source.py, and the folder with contrasts.csv.
"""
import csv,gzip,math,statistics,re,sys
from pathlib import Path
from collections import defaultdict
import openpyxl
from test_math import exact


def run(cache,folder):
    with gzip.open(cache/'GSE297069_series_matrix.txt.gz','rt') as f:
        meta={row[0][8:]:row[1:] for row in csv.reader(f,delimiter='\t') if row and row[0] in
              ('!Sample_title','!Sample_description','!Sample_source_name_ch1')}
    layout={}
    for line,title,lab in zip(meta['source_name_ch1'],meta['title'],meta['description'],strict=True):
        key=lab.split()[-1].replace('.','-')
        assert key not in layout
        assert ('vehicle' in title)!=('ARD-1676' in title)
        layout[key]=(line,'ARD-1676' in title)
    book=openpyxl.load_workbook(cache/'mmc2.xlsx',read_only=True,data_only=True)
    published={v[0]:v[1] for v in book.worksheets[1].iter_rows(min_row=2,values_only=True) if v[0]}
    assert len(published)==72
    targets={label:label.split('_')[-1] if 'ENSG' in label else label for label in published}
    levels=set(targets.values())
    hits=defaultdict(list)
    with gzip.open(cache/'GSE297069_gene_expected_count.annot.txt.gz','rt') as f:
        reader=csv.reader(f,delimiter='\t')
        header=next(reader)
        libraries=header[4:]
        assert len(libraries)==len(layout)==24 and set(libraries)==set(layout)
        ratios=[[] for key in libraries]
        for r in reader:
            ident,_,gene=r[:3]
            y=list(map(int,r[4:]))
            if min(y)>0:
                center=statistics.geometric_mean(y)
                for j,k in enumerate(y):ratios[j].append(k/center)
            if ident in levels:hits[ident].append((ident,y))
            if gene in levels and gene!=ident:hits[gene].append((ident,y))
    s=list(map(statistics.median,ratios))
    records={}
    assert {k for k in levels if len(hits[k])!=1}=={'PDE8B'}
    print('PDE8B choices',[(k,sum(y)) for k,y in hits['PDE8B']])
    for label,target in targets.items():
        ident,y=max(hits[target],key=lambda pair:sum(pair[1]))
        rows=[]
        for line in ('HT179','HT180','SB3','SB17'):
            pair=[]
            for exposed in (False,True):
                vec=[math.log2(v/s[j]+.5) for j,v in enumerate(y) if layout[libraries[j]]==(line,exposed)]
                assert len(vec)==3
                pair.append(statistics.mean(vec))
            rows.append(pair)
        direct=exact(rows,published[label])
        sign=-1 if published[label]>0 else 1
        ctrl=min(sign*(b-a) for a,b in rows[:2])
        ex=label in {'PCDH1','ENSG00000273312','LINC01886','LINC01894'}
        records[label]=(ident,direct,ctrl>0,ctrl>=math.log2(1.25),ex)
    with (folder/'contrasts.csv').open() as f:
        observed={r['gene']:(r['id'],*[r[k]=='True' for k in ['rule','control_both','control_both_1p25','exception']])
                  for r in csv.DictReader(f)}
    assert observed==records
    counts=[sum(x[1] for x in records.values())]+[sum(x[j] for x in records.values() if not x[4]) for j in (2,3)]
    print('All 72 checked, joint / control / 1.25',counts)


if __name__=='__main__':
    if not __debug__:raise ValueError('Keep assertions enabled')
    run(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).with_name('results'))
