"""FANTOM5 hg38 reprocessed7 data served by UCSC.
Use only the fields needed, not HTML decorations or request timestamps.
"""
from identity import *
import csv,hashlib,json,urllib.request,time

def columns(k,v):
    keys=(['chrom','chromStart','chromEnd','name','strand','thickStart','thickEnd']
        if k=='robustPeaks' else ['chrom','start','end','value'])
    return [{q:t[q] for q in keys} for t in v[k]]
def digestcols(y):
    return hashlib.sha256(json.dumps(y,sort_keys=True,separators=(',',':')).encode()).hexdigest()
def get(directory,m):
    k=m['track']
    dest=directory/(m['id']+'.json')
    if dest.exists():raw=dest.read_bytes()
    else:
        with urllib.request.urlopen(m['url'],timeout=65) as req:raw=req.read(6000000)
        time.sleep(1.1)
    v=json.loads(raw)
    assert (v['genome'],v['chrom'],v['start'],v['end'])==('hg38','chrX',67541000,67572000)
    y=columns(k,v)
    assert len(y)==int(m['rows']) and digestcols(y)==m['sha256'],k
    if not dest.exists():dest.write_bytes(raw)
    return y
def run(folder,out):
    d=folder/'caps';d.mkdir(parents=True,exist_ok=True)
    rows=list(csv.DictReader(open(HERE/'caps.tsv'),delimiter='\t'))
    assert len(set(a['id'] for a in rows))==len(rows)
    counts=[];peaks=[]
    for m in rows:
        y=get(d,m)
        if m['id']=='robustPeaks':
            for r in y:
                a=r['chromStart']+1;b=r['chromEnd']
                peaks.append(dict(name=r['name'],strand=r['strand'],first=a,last=b,summit=r['thickStart']+1,
                            distance_to_v2=max(0,a-67568889,67568889-b),within_margin=a<=67569072 and b>=67568839,
                            canonical=a<=67544021<=b))
            continue
        assert all(t['chrom']=='chrX' and t['start']<t['end'] and t['value']>=0 for t in y)
        assert all(a['end']<=b['start'] for a,b in zip(y,y[1:]))
        def count(a,b):
            return sum(max(0,min(v['end'],b)-max(v['start'],a-1))*v['value'] for v in y)
        k=m['track']
        grp=('total' if k.startswith('TotalCounts') else 'timecourse' if k.startswith('MyoblastDifferentiation')
             else 'primary' if k.startswith(('SkeletalMuscleCells','SkeletalMuscleSatellite','MyoblastDonor')) else 'tissue')
        counts.append(dict(id=m['id'],group=grp,tissue=k.split('_')[0],canonical_region=count(67543800,67544200),
                    v2_exon=count(67568889,67569022),margin=count(67568839,67569072),
                    before_or_at_cds=count(67568889,67569003),long_exon=count(67568836,67569022),
                    narrow_start=count(67568879,67568899),local=count(67568600,67569200),
                    upstream_2kb=count(67566836,67568835)))
    write(out,'caps',counts);write(out,'peaks',peaks)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable checks')
    run(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else HERE/'results')
