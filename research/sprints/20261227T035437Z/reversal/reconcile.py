"""Independent, standard-library normalization check for cross.py.
Run after cross.py against the same two Gene Expression Omnibus tables.
python reconcile.py INPUT [OUTPUT]
"""
import csv
import gzip
from pathlib import Path
from collections import Counter
import sys
from statistics import mean
from math import isclose

GENES=('Sln','Atp2a1','Atp2a2','Chrng')
# First-pass estimates in the independent four-comparison review.
REPLAY={
    ('ar52','AR113Q'):(68.0368,14.1256,16.0617),
    ('ar52','ASO'):(23.5029,13.9702,16.7754),
    ('sca1','case'):(170.966,28.6052,1.70171),
    ('r62','case'):(140.817,24.6037,128.471)
}


def totals(path,cols):
    with gzip.open(path,'rt') as stream:
        rows=list(csv.DictReader(stream))
    symbols=Counter(row['external_gene_name'] for row in rows)
    assert all(symbols[g]==1 for g in GENES)
    by_gene={row['external_gene_name']:row for row in rows
             if row['external_gene_name'] in GENES}
    assert set(rows[0])-set(cols)==({'gene_id','entrezgene_id','external_gene_name','description'}
      | ({'transcript_id(s)'} if 'transcript_id(s)' in rows[0] else set()))
    for unique in (False,True):
        subset=rows if not unique else [r for r in rows if
            r['external_gene_name'] not in {'NA','','NaN'} and symbols[r['external_gene_name']]==1]
        depths={c:sum(float(r[c]) for r in subset) for c in cols}
        yield {c:{g:float(by_gene[g][c])/depths[c] for g in GENES} for c in cols},len(subset)


def estimate(data,cases,controls,gene):
    def ratio(group):
        return mean(data[x]['Sln'] for x in group)/mean(data[x][gene] for x in group)
    return ratio(cases)/ratio(controls)


def check(folder,out):
    with (out/'external.csv').open() as f:
        bench={(r['cohort'],r['condition'],r['divisor']):r
               for r in csv.DictReader(f) if r['scale']=='CPM' and r['control']=='WT'}
    labels=lambda a,b:[f'07587-ZY-{i}' for i in range(a,b)]
    ar={'WT':labels(13,17),'AR113Q':labels(17,21),'ASO':labels(21,25)}
    sets={
        ('ar52','AR113Q'):(ar['AR113Q'],ar['WT']),
        ('ar52','ASO'):(ar['ASO'],ar['WT']),
        ('sca1','case'):(['SCA1-dz1','SCA1-dz2','SCA1-dz3R'],['SCA1-WT1','SCA1-WT2','SCA1-WT4']),
        ('r62','case'):([f'R62-dz{i}' for i in range(1,5)],[f'R62-WT{i}' for i in range(1,5)])
    }
    design=[
      ('GSE305395_07587-ZY_gene_expected_count.csv.gz',list(sets)[:2]),
      ('GSE329198_15377-CK_rsem.merged.gene_counts.annot.csv.gz',list(sets)[2:])]
    rows=[]
    for file,keys in design:
        headers=sorted(set(c for key in keys for group in sets[key] for c in group))
        (allrows,n1),(filtered,n2)=totals(folder/file,headers)
        for key in keys:
            group,ref=sets[key]
            for g,target in zip(GENES[1:],REPLAY[key]):
                est=lambda x:estimate(x,group,ref,g)
                a,b=est(allrows),est(filtered)
                old=bench[(*key,g)]
                assert isclose(a,target,rel_tol=4.99e-6), (key,g,a,target)
                assert isclose(b,float(old['fold']),rel_tol=5e-9), (key,g,b,old['fold'])
                both=[estimate(filtered,[i for i in group if i!=u],[j for j in ref if j!=v],g)
                      for u in group for v in ref]
                for observed,expected in [(min(both),old['low']),(max(both),old['high'])]:
                    assert isclose(observed,float(expected),rel_tol=5e-9)
                rows.append([*key,g,n1,n2,round(a,8),round(b,8),round(100*(a/b-1),6)])
    with (out/'reconcile.csv').open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['cohort','condition','divisor','all_rows','unique_rows',
                    'all_row_fold','unique_row_fold','percent_difference'])
        w.writerows(rows)
    print('Largest absolute percentage difference',max(abs(r[-1]) for r in rows))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Keep assertions enabled')
    check(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).with_name('results'))
