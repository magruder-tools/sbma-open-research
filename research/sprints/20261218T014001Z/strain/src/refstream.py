"""Stream the Ensembl 102 mouse primary assembly to the flank-specificity check."""
from pathlib import Path
import hashlib,subprocess as sp,requests,time,sys,concurrent.futures as cf
here=Path(__file__).resolve().parent
genome='https://ftp.ensembl.org/pub/release-102/fasta/mus_musculus/dna/Mus_musculus.GRCm38.dna.primary_assembly.fa.gz'
length=805984352
width=8*1024**2
def fetch(start):
    stop=min(start+width,length)
    for attempt in range(7):
        try:
            headers={'Range':f'bytes={start}-{stop-1}','Accept-Encoding':'identity'}
            with requests.get(genome,headers=headers,stream=True,timeout=(35,150)) as r:
                r.raise_for_status()
                assert r.status_code==206 and r.headers['Content-Range']==f'bytes {start}-{stop-1}/{length}'
                b=r.content
                assert len(b)==stop-start
            return b
        except (requests.RequestException,AssertionError) as ex:
            print('Retry',start,str(ex),file=sys.stderr,flush=True)
            if attempt==6:raise
            time.sleep(min(2**attempt,30))

def run(gencode):
    with gencode.open('rb') as f:
        assert hashlib.file_digest(f,'sha256').hexdigest()=='5139cf409a680b60434716ca10ad4e474cbbe5d2e4d11af7553edfad8ed73670'
    sp.run(['g++','-O3','-std=c++17',str(here/'specific.cpp'),'-lz','-o','specific'],check=True)
    digest=hashlib.sha256()
    with open('specific.tsv.part','wb') as out, sp.Popen(['./specific',str(gencode)],stdin=sp.PIPE,stdout=out) as process, cf.ThreadPoolExecutor(2) as pool:
        starts=range(0,length,width)
        for start,b in zip(starts,pool.map(fetch,starts)):
            digest.update(b);process.stdin.write(b)
            if not start%(width*5):print(start,len(b),flush=True)
        process.stdin.close()
        assert process.wait()==0
    print(genome,length,digest.hexdigest(),flush=True)
    assert digest.hexdigest()=='285bc481d583ab65b13d91853bf743acf950710afb3302264a4b4f116b6049c1'
    Path('specific.tsv.part').replace('specific.tsv')
if __name__=='__main__':run(Path(sys.argv[1]).resolve())
