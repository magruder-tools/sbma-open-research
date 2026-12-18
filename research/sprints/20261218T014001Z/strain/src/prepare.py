"""Rebuild the mouse-only RNA check from checksummed public inputs using a new directory."""
from pathlib import Path
import argparse, csv, gzip, hashlib, os, re, shutil, subprocess as sp, sys, time
import requests
import pandas as pd
import build, atlasbins, distinct
here=Path(__file__).resolve().parent
root=here.parent
sys.path.insert(0,str(root.parent/'comparator'))
from reference import make_map
def download(r,folder):
    """The FASTQ files are intentional compressed prefixes. Never accept the wrong byte range."""
    url,n=r['url'],int(r['bytes'])
    f=folder/r['file']
    assert url.startswith('https://') and f.parent==folder
    prefix='block' in r and r['block']!='full'
    if not f.exists():
        print('Fetching',f.name,flush=True)
        tmp=folder/(f.name+'.part')
        with tmp.open('wb') as out:
            block=8*1024**2 if prefix else n
            for start in range(0,n,block):
                stop=min(start+block,n)
                for attempt in range(5):
                    h={'Accept-Encoding':'identity'}
                    if prefix:h['Range']=f'bytes={start}-{stop-1}'
                    try:
                        with requests.get(url,headers=h,stream=True,timeout=(20,180)) as r0:
                            r0.raise_for_status()
                            if prefix:
                                assert r0.status_code==206 and r0.headers['Content-Range'].startswith(f'bytes {start}-{stop-1}/')
                            out.seek(start);out.truncate()
                            for b in r0.iter_content(chunk_size=262144):out.write(b)
                            assert out.tell()==stop
                        break
                    except (requests.RequestException,AssertionError):
                        if attempt==4:raise
                        time.sleep(2**attempt)
        tmp.replace(f)
    with f.open('rb') as stream:
        assert f.stat().st_size==n and hashlib.file_digest(stream,'sha256').hexdigest()==r['sha256'],f.name
def table(file):
    return list(csv.DictReader((root/file).open(),delimiter='\t'))
def analyze(reader_dir,dest,check_python=False):
    dest.mkdir(exist_ok=True,parents=True)
    reader_dir.mkdir(exist_ok=True,parents=True)
    for p in [reader_dir,dest]:
        assert p!=root and root not in p.parents and not any(c.isspace() for c in str(p))
    reads=table('reads.tsv')
    for r in table('reference.tsv')+reads:download(r,reader_dir)
    assert len(reads)==82
    for exe in ['fastq-dump','vdb-validate','g++']:
        if not shutil.which(exe):raise SystemExit('Install '+exe+' on PATH before running')
    os.chdir(dest)
    sources={r['run']:r for r in reads if r['block']=='first'}
    tabs={}
    for group in ('first','second','short'):
        rows=[r for r in reads if (group==r['block'] or
            (group=='short' and r['block']=='first' and r['GSE'] in ('111775','193539','125654','268106')))]
        tabs[group]={r['run']:reader_dir/r['file'] for r in rows}
        with open(group+'.txt','w') as f:
            for name,path in tabs[group].items():f.write(name+'\t'+str(path)+'\n')
    assert [len(tabs[g]) for g in tabs]==[54,26,26]
    groups=pd.DataFrame(sources.values())[['run','GSE','group']].rename(columns={'GSE':'study'})
    groups.to_csv('groups.tsv',sep='\t',index=False)
    gtf=reader_dir/'Mus_musculus.GRCm38.102.gtf.gz'
    # Build candidate sites in a separate folder without modifying the cached files.
    for f in table('reference.tsv'):
        g=Path(f['file'])
        if not g.exists():g.symlink_to(reader_dir/g)
        assert g.resolve()==(reader_dir/g).resolve()
    build.main(dest,gtf)
    assert sum(1 for _ in open('candidates.tsv'))==57684
    def command(k,out,inp,start,cap):
        return ['./vote'+str(k),'candidates.tsv','Mus_musculus.GRCm38.cdna.all.fa.gz',
             'Mus_musculus_aj.A_J_v1.cdna.all.fa.gz',f'rb{k}.tsv',out,inp,str(start),str(cap)]
    for k,need in [(31,43411),(23,43318),(21,43127)]:
        sp.run(['g++','-O3','-std=c++17',f'-DWINDOW={k}',str(here/'vote.cpp'),'-lz','-o',f'vote{k}'],check=True)
        tasks=[('counts.tsv','first.txt',0,100000),('later.tsv','second.txt',200000,100000)] if k==31 else [(f'by{k}.tsv','short.txt',0,200000)]
        for out,inp,start,cap in tasks:
            s=sp.run(command(k,out,inp,start,cap),check=True,stderr=sp.PIPE,text=True).stderr
            counts=dict(re.findall(r'(SRR\d+) (\d+) records',s))
            expected=set(tabs[inp.split('.')[0]])
            assert set(counts)==expected
            if k==31 and start:assert set(counts.values())=={'100000'}
            if k==31 and not start:
                assert sum(int(n)==100000 for n in counts.values())==51
            Path(out+'.log').write_text(s)
        assert sum(1 for _ in open(f'rb{k}.tsv'))==need
    for r in reads:
        if r['block']!='full':continue
        run=r['run']
        expected={'SRR6829626':8011534,'SRR6829632':11922626}[run]
        sra=reader_dir/r['file']
        sp.run(['vdb-validate',str(sra)],check=True)
        Path('sra.txt').write_text(run+'\t/dev/stdin\n')
        with sp.Popen(['fastq-dump','-Z',str(sra)],stdout=sp.PIPE) as p:
            procs=[sp.Popen(command(k,f'{run}.{k}.tsv','sra.txt',0,20000000),stdin=sp.PIPE) for k in (31,23,21)]
            with gzip.open(tabs['first'][run],'rb') as old:
                for i in range(100):
                    lines=[]
                    for j in range(1000):
                        a=[p.stdout.readline() for _ in range(4)]
                        b=[old.readline() for _ in range(4)]
                        assert a[1::2]==b[1::2] and len(a[1])==52
                        lines.extend(a)
                    for q in procs:q.stdin.write(b''.join(lines))
            n=400000
            while data:=p.stdout.read(1048576):
                n+=data.count(b'\n')
                for q in procs:q.stdin.write(data)
            for q in procs:q.stdin.close()
            status=[q.wait() for q in procs]
            assert p.wait()==0 and n==4*expected and status==[0,0,0]
    _,ann=make_map(reader_dir)
    atlasbins.bins(atlasbins.profiles(reader_dir),ann).to_csv('tissues.csv')
    if check_python:
        bank=distinct.bank(Path('candidates.tsv'),Path('rb31.tsv'))
        for block,skip,out in [('first',0,'counts.tsv'),('second',200000,'later.tsv')]:
            files={k:p for k,p in tabs[block].items() if sources[k]['GSE'] in ['193539','260764']}
            assert len(files)==20
            distinct.verify(files,skip,Path(out),bank)
    print('Mouse read checks complete',flush=True)
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('cache',type=Path)
    parser.add_argument('work',type=Path)
    parser.add_argument('--verify-python',action='store_true')
    args=parser.parse_args()
    analyze(args.cache.resolve(),args.work.resolve(),args.verify_python)
