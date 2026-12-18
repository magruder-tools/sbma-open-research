"""X02 independent parsing of posted tables. No pandas or external gene symbols."""
from pathlib import Path
import csv, gzip, io, math, statistics, sys, tarfile
import openpyxl

def check(folder):
    def flat(name):
        f = gzip.open(next(folder.glob(name)), 'rt')
        tab=csv.reader(f,delimiter='\t')
        header=next(tab)
        a={r[0]:[float(x) for x in r[1:]] for r in tab if r[0].startswith('ENSMUSG')}
        f.close()
        return header[1:],a
    h,own=flat('GSE193539_Raw*gz')
    k,veh=flat('GSE202787_Raw*gz')
    mi=[k.index('M'+str(j)) for j in range(1,13,2)]
    # The transcript->gene key here is taken from exons.
    m={}
    with gzip.open(folder/'Mus_musculus.GRCm38.102.gtf.gz','rt') as stream:
        for line in stream:
            if '\texon\t' in line:
                gene=line.split('gene_id "')[1].split('"')[0]
                tx=line.split('transcript_id "')[1].split('"')[0]
                assert m.setdefault(tx,gene)==gene
    md={}
    with tarfile.open(folder/'GSE221480_RAW.tar') as top:
        for mem in top:
            if '_WT_sal_' not in mem.name:continue
            with tarfile.open(fileobj=io.BytesIO(top.extractfile(mem).read()),mode='r:gz') as sub:
                f=next(t for t in sub if t.name.endswith('quant.sf'))
                a={}
                for r in csv.DictReader(io.TextIOWrapper(sub.extractfile(f)),delimiter='\t'):
                    g=m[r['Name']]
                    a[g]=a.get(g,0)+float(r['NumReads'])
                for g in a:md.setdefault(g,[]).append(a[g])
    ids=sorted(set(own)&set(veh)&set(md))
    def c(d,j):
        denom=math.fsum(d[g][j] for g in ids)/1e6
        return {g:d[g][j]/denom for g in ids}
    def score(d,jj):
        lib=[c(d,j) for j in jj]
        return {g:math.log2(statistics.fmean(x[g] for x in lib)+.5) for g in ids}
    w,d,t,a,b=[score(dct,jj) for dct,jj in ((own,range(4)),(own,range(4,7)),(own,range(7,12)),(veh,mi),(md,range(4)))]
    book=openpyxl.load_workbook(folder/'amirdata.xlsx',read_only=True,data_only=True)
    def rows(s):return book[s].iter_rows(min_row=2,values_only=True)
    sign={r[3]:r[4] for r in rows('DEGs_AR100Q_vs_WT')}
    claims={r[3]:r[4] for r in rows('Rescued genes') if r[3] in d}
    def ok(g,ref):return sign[g]*(d[g]-ref[g])>0 and (t[g]-ref[g])**2 < (d[g]-ref[g])**2
    print('Shared genes',len(ids))
    for cat in ['Totally rescued','Partially rescued','All']:
        gs=[g for g in claims if cat=='All' or claims[g]==cat]
        print(cat,len(gs),'own, vehicle, 2mo, both',*(sum(all(ok(g,z) for z in refs) for g in gs)
                                                    for refs in ([w],[a],[b],[a,b])))
if __name__=='__main__':check(Path(sys.argv[1]))
