"""Download public study material locally. Do not redistribute source files."""
from pathlib import Path
from check import *
import requests,time
ENA='https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA259286&result=read_run&fields=run_accession,experiment_accession,sample_accession,sample_title,experiment_title,library_name,library_strategy,library_source,library_selection,library_layout,instrument_model,read_count,base_count,fastq_ftp,fastq_md5,fastq_bytes,sra_ftp,submitted_ftp&format=tsv'
FA='https://ftp.ensembl.org/pub/release-102/fasta/mus_musculus/'
src={'GSE60691.txt':'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE60691&targ=gsm&form=text&view=full','cen.tsv':ENA,
    MM:FA+'cdna/'+MM,'mmnon.fasta.gz':FA+'ncrna/Mus_musculus.GRCm38.ncrna.fa.gz','arh.fa':'https://www.ebi.ac.uk/ena/browser/api/fasta/M20132.1',
    'suppc.pdf':'https://www.jci.org/articles/view/73214/sd/pdf/render/1'}
src.update({p:'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE60nnn/GSE60691/suppl/'+p for p in FILES})
def run(root):
    (root/'csmall').mkdir(exist_ok=True,parents=True)
    for name,u in src.items():
        p=root/name
        if not p.exists():
            r=requests.get(u,timeout=120);r.raise_for_status();p.write_bytes(r.content)
    assert md5less(root/MM)=='2947b18c23ca387ca5509a298c8feaa09b719c0110852851892e973da60ff655'
    assert md5less(root/'mmnon.fasta.gz')=='73da1c71a2bd19ea831faa08eb2f4fa64b3e757e8c48a5684944976a2d98a006'
    assert [md5less(root/f) for f in FILES]==['1ec0367c6f0f48087fd9e27b67fda57c9c77c847765fafdf52460c9202874c7f','75c12f6c67e16245d584146c78ce7d7bf14d3ddc5aeae6f130071c5245df470f']
    rows=list(csv.DictReader((root/'cen.tsv').open(),delimiter='\t'))
    idx=json.loads((Path(__file__).parent/'small.json').read_text())
    for run in getmeta(root).values():
        row,=[r for r in rows if r['run_accession']==run]
        u='https://'+row['fastq_ftp'].split(';')[0]
        assert u.startswith('https://ftp.sra.ebi.ac.uk/vol1/fastq/')and u.endswith('/'+run+'_1.fastq.gz')
        p=root/'csmall'/(run+'.1')
        if not p.exists():
            for j in range(8):
                if j:time.sleep(min(30,2**j))
                try:
                    with requests.get(u,headers={'Range':'bytes=0-8388607','Accept-Encoding':'identity'},stream=True,timeout=100)as r:
                        if r.status_code!=206:continue
                        assert r.headers['Content-Range']=='bytes 0-8388607/'+row['fastq_bytes'].split(';')[0]
                        z=r.content
                        assert hashlib.sha256(z).hexdigest()==idx[run]
                        p.write_bytes(z);break
                except requests.RequestException:pass
        assert md5less(p)==idx[run]
if __name__=='__main__':run(Path(sys.argv[1]))
