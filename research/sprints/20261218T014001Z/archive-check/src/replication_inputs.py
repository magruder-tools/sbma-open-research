"""Fetch small disjoint R1 archive intervals and public same-model technical controls."""
from archive import *
CONTROL='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE221nnn/GSE221480/matrix/GSE221480_series_matrix.txt.gz'
CONTROL_ENA=FASTQ.replace('PRJNA796563','PRJNA914643')
UNIT=8*1024**2
def more(a,q):
    run=q['run_accession']
    url='https://'+q['fastq_ftp'].split(';')[0]
    primary=run.startswith('SRR175')
    assert url.endswith(run+'_1.fastq.gz')
    n=5 if primary else 1
    engine=zlib.decompressobj(31)
    raw=0;info=[]
    for j in range(n):
        f=a.inputs/(f'{run}_1.8MiB' if j==0 else f'{run}_1.8MiB.part{j}')
        if j==0:fetch(url,f,UNIT)
        elif not f.exists():
            low=j*UNIT;high=(j+1)*UNIT-1
            req=urllib.request.Request(url,headers={'Accept-Encoding':'identity','Range':f'bytes={low}-{high}'})
            for it in range(4):
                try:
                    with urllib.request.urlopen(req,timeout=120) as r:
                        assert r.status==206 and r.headers['Content-Range'].startswith(f'bytes {low}-{high}/')
                        data=r.read(UNIT+1)
                        if len(data)!=UNIT:raise OSError('Partial response')
                    break
                except OSError:
                    if it==3:raise
                    time.sleep(2**it)
            tmp=f.with_suffix('.tmp');tmp.write_bytes(data);tmp.replace(f)
        data=f.read_bytes();assert len(data)==UNIT
        unz=engine.decompress(data)
        if j==0:
            assert unz.startswith(('@'+run+'.').encode())
            first=unz.split(b'\n',2)[:2]
            L=len(first[1]);flow=first[0].decode().split()
            flow=flow[1].split(':')[2] if len(flow)>1 and flow[1].count(':')>=3 else 'unavailable'
        raw+=unz.count(b'\n')
        info.append(dict(run=run,gsm=q['library_name'],url=url,filename=f.name,start_byte=j*UNIT,end_byte=(j+1)*UNIT-1,
                        sha256=hashlib.sha256(data).hexdigest(),read_length=L,first_flowcell=flow,
                        cumulative_complete_reads=raw//4))
    print(run,raw//4,'complete reads',flush=True)
    return info
def main(a):
    docs=[fetch(CONTROL_ENA,a.inputs/'control_fastq.tsv'),fetch(CONTROL,a.inputs/'GSE221480_series_matrix.txt.gz')]
    write(a.out/'control_inputs.tsv',docs)
    design=[]
    for src in ['fastq.tsv','control_fastq.tsv']:
        design+=list(csv.DictReader((a.inputs/src).open(),delimiter='\t'))
    design.sort(key=lambda z:z['library_name'])
    assert len(design)==27
    # A transient archive failure for one run should not prevent the remaining downloads.
    def attempt(row):
        try:return more(a,row)
        except OSError as e:
            print('Incomplete',row['run_accession'],str(e),flush=True)
            return []
    with ThreadPoolExecutor(max_workers=2) as pool:
        rows=[]
        for q in pool.map(attempt,design):
            rows+=q
            if rows:write(a.out/'replication_ranges.tsv',rows)
    if len(rows)!=75:raise RuntimeError('At least one read range unavailable. Rerun to resume cached blocks.')
if __name__=='__main__':main(arguments())
