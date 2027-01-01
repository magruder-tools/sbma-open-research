"""Check the printed SBMA and SCA1 row labels using only two local public files.
Python 3.9+. No third-party packages, execution of archive contents or network calls.
Usage: python3 verify_table.py gkae310_supplemental_files.zip GSE248085_RAW.tar
"""
import csv
import gzip
import hashlib
import io
import math
import statistics
import sys
import tarfile
import zipfile
import xml.etree.ElementTree as ET
from collections import defaultdict
from pathlib import Path

SUPPLEMENT="12b8c056136115c5baca927014deabd17057ef53c41272267cb876bd898c3b18"
GEO="1df7e90683c65475595bddeda4ed55f2ffb352a103fedfae45fccac4190981d0"

def check(v,why):
    if not v:raise ValueError(why)

def authenticate(name,sha):
    raw=Path(name).read_bytes()
    check(hashlib.sha256(raw).hexdigest()==sha,"Different input version. Stop and check source: "+str(name))
    return io.BytesIO(raw)

def sheets(file):
    with zipfile.ZipFile(file) as outer:
        book=io.BytesIO(outer.read('PE-CORE Supplementary Table.xlsx'))
    with zipfile.ZipFile(book) as z:
        strings=[''.join(c.text or '' for c in s.findall('.//{*}t'))
                 for s in ET.fromstring(z.read('xl/sharedStrings.xml')).findall('{*}si')]
        for n in [1,2]:
            sheet=ET.fromstring(z.read('xl/worksheets/sheet%d.xml'%n))
            rows=[]
            for i,row in enumerate(sheet.findall('.//{*}sheetData/{*}row'),1):
                cells=row.findall('{*}c')
                check([c.get('r') for c in cells]==[col+str(i) for col in 'ABCDEFGHIJK'],'cell addresses')
                values=[]
                for c in cells:
                    v=c.findtext('{*}v')
                    values.append(strings[int(v)] if c.get('t')=='s' else float(v))
                rows.append(values)
            yield rows

def counts(archive):
    cols={}
    with tarfile.open(fileobj=archive,mode='r:') as t:
        for entry in t.getmembers():
            with gzip.open(t.extractfile(entry),'rt') as f:
                d=csv.reader(f,delimiter=' ')
                geneid,col=next(d)
                check(geneid=='Geneid' and entry.name.endswith('_'+col+'.txt.gz'),'column identity')
                vals={gene:int(count) for _,gene,count in d}
                check(len(vals)==63241,'identifier count')
                cols[col]=vals
    check(len(cols)==8,'sample count')
    return cols

def diagnose(rows,cols):
    # Build an index of every archived four-sample vector in the workbook column order.
    data=[cols[k] for k in rows[0][7:]]
    check(len(data)==4 and all(c.keys()==data[0].keys() for c in data),'shared keys')
    ratios=[[] for c in data]
    index=defaultdict(list)
    for gene in data[0]:
        v=tuple(c[gene] for c in data)
        index[v].append(gene)
        if min(v)>0:
            log=[math.log(x) for x in v]
            mean=math.fsum(log)/4
            for a,b in zip(ratios,log):a.append(b-mean)
    scale=[math.exp(statistics.median(q)) for q in ratios]
    print("  Columns:",", ".join(rows[0][7:]))
    print("  Factors:",' '.join('%.10f'%v for v in scale))
    assignments=[]
    errors=[]
    for i,row in enumerate(rows[1:],2):
        # Match before using the printed name, effect or p-value.
        raw=[a*b for a,b in zip(row[7:],scale)]
        key=tuple(round(a) for a in raw)
        errors.extend(abs(a-b) for a,b in zip(raw,key))
        check(max(errors[-4:])<1e-7 and len(index[key])==1,'not uniquely recovered at row '+str(i))
        assignments.append((i,index[key][0],key))
    print("  Unique vectors:",len(assignments),"  Max rounding deviation: %.3g"%max(errors))
    names={r[0]:i for i,r in enumerate(rows[1:],2)}
    check(len(names)==len(assignments) and set(names)=={g for _,g,_ in assignments},'name membership')
    out=[]
    for i,g,raw in assignments:
        r=rows[i-1]
        check(rows[names[g]-1][2]*r[2]>0,'change of sign block')
        out.append((i,names[g],'positive' if r[2]>0 else 'negative',r[0]==g))
        if i in (275,390,416,534):
            print('  Row %d, printed %s, vector %s, matches %s (label in row %d)'%(i,r[0],raw,g,names[g]))
    for sign in ['positive','negative']:
        result=[ok for _,_,block,ok in out if block==sign]
        print('  %s printed names agreeing: %d/%d'%(sign,sum(result),len(result)))
    first=sorted(assignments,key=lambda x:-abs(rows[x[0]-1][2]))[:10]
    print('  Shared names among first ten by absolute coefficient:',len({rows[i-1][0] for i,_,_ in first}&{g for _,g,_ in first}))
    return out

def main(supplement,geo):
    book=authenticate(supplement,SUPPLEMENT)
    col=counts(authenticate(geo,GEO))
    for name,rows in zip(['SBMA','SCA1'],sheets(book)):
        print(name)
        diagnose(rows,col)
    print("Only these archived versions were checked. No cause or biological effect is inferred.")

if __name__=='__main__':
    if len(sys.argv)!=3:sys.exit(__doc__)
    main(*sys.argv[1:])
