"""Exploratory specificity filter. Exclude nearby variant catalog entries as well.
python catalog.py INPUT WORK
"""
import sys,csv,gzip
from glob import glob
from pathlib import Path
from collections import Counter,defaultdict
from replay import table


def run(folder,work):
    panel=table(work/'panel.tsv')
    hits=table(work/'hits.tsv')
    count=Counter(int(r['index']) for r in hits)
    exact=[r for r in hits if r['errors']=='0']
    n_exact=Counter(int(r['index']) for r in exact)
    # Look up every coordinate in the 31-base region of each exact singleton.
    region=defaultdict(list)
    distinct={}
    for h in exact:
        j=int(h['index'])
        if (n_exact[j]==1 and h['expected_center']=='1'
            and panel[j]['chr']==h['contig']):
            pos=int(h['position1'])
            distinct[j]=pos
            for k in range(pos-15,pos+16):region[(h['contig'],k)].append(j)
    files=['A_J.mgp.v5.snps.dbSNP142.vcf.gz','C57BL_6NJ.mgp.v5.snps.dbSNP142.vcf.gz']
    entries=[set(),set()]
    for i,path in enumerate(files):
        n=0
        with gzip.open(folder/path,'rb') as f:
            for r in f:
                if r[:1]==b'#':continue
                c,p,rest=r.split(b'\t',2)
                n+=1
                key=(c.decode(),int(p))
                if key in region:entries[i].update(region[key])
        assert n>10000
        print(path,n,'records',len(entries[i]),'windows with catalog overlap',flush=True)
    with (work/'specific.tsv').open('w') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(['index','exact','within_one','unique_exact','unique_strict','strict_no_catalog'])
        for j in range(len(panel)):
            one=j in distinct
            strict=one and count[j]==1
            background=not any(j in e for e in entries)
            w.writerow([j,n_exact[j],count[j],int(one),int(strict),int(strict and background)])


if __name__=='__main__':
    if not __debug__:raise ValueError('Keep assertions on')
    run(*map(Path,sys.argv[1:3]))
