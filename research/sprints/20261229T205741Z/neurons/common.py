from pathlib import Path
import sys,re,tarfile
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'muscle'))
import shared
from shared import np,pd,csv,gzip,io,write
def files(folder,series):
    return shared.source(folder,series,HERE/'sources.tsv')
def meta(src,series):
    t={}
    with gzip.open(src[series+'_series_matrix.txt.gz'],'rt') as f:
        for row in csv.reader(f,delimiter='\t'):
            if not row:continue
            if row[0].startswith('!Sample_'):t.setdefault(row[0][8:],[]).append(row[1:])
            if row[0]=='!series_matrix_table_begin':break
    return t
