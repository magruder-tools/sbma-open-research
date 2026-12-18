"""Optional downloads for H09. Public study data for local processing only."""
from pathlib import Path
import sys,time,csv,requests,hashlib,json
from concurrent.futures import ThreadPoolExecutor
from verify import RUNS,HASH
from geometry import COUNTS
ENA='https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA1549808&result=read_run&fields=run_accession,experiment_accession,sample_accession,sample_title,experiment_title,library_name,library_strategy,library_source,library_selection,library_layout,instrument_model,read_count,base_count,fastq_ftp,fastq_md5,fastq_bytes,sra_ftp,submitted_ftp&format=tsv'
PUBLIC={COUNTS:'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE352nnn/GSE352020/suppl/'+COUNTS,
 'GSE352020.txt':'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE352020&targ=gsm&form=text&view=full',
 'arh.fa':'https://www.ebi.ac.uk/ena/browser/api/fasta/M20132.1',
 'flyena.tsv':ENA,
 'fgseq.fa.gz':'https://ftp.ensembl.org/pub/release-115/fasta/drosophila_melanogaster/cdna/Drosophila_melanogaster.BDGP6.54.cdna.all.fa.gz'}
WIDTH=8*1024**2
THORAX=['SRR'+str(x)for x in range(41339280,41339275,-1)]
def part(url,size,p):
    a=p*WIDTH
    for j in range(10):
        if j:time.sleep(min(30,2**j))
        try:
            with requests.get(url,headers={'Range':f'bytes={a}-{a+WIDTH-1}','Accept-Encoding':'identity'},stream=True,timeout=90)as r:
                if r.status_code!=206:continue
                assert r.headers['Content-Range']==f'bytes {a}-{a+WIDTH-1}/{size}'
                z=r.content
                if len(z)==WIDTH:return z
        except requests.RequestException:pass
    raise RuntimeError(url)
def run(root,stage):
    root=Path(root)
    root.mkdir(exist_ok=True,parents=True)
    for name,url in PUBLIC.items():
        if stage=='basic' and name not in (COUNTS,'GSE352020.txt'):continue
        if (root/name).exists():continue
        r=requests.get(url,timeout=90)
        r.raise_for_status()
        (root/name).write_bytes(r.content)
    if stage=='basic':return
    manifest={**HASH}
    path=Path(__file__).parent/'thorax.json'
    if path.exists():manifest.update(json.loads(path.read_text()))
    for run in (RUNS if stage=='heads'else THORAX):
        row,=[r for r in csv.DictReader((root/'flyena.tsv').open(),delimiter='\t') if r['run_accession']==run]
        for m in range(2 if run in RUNS else 1):
            url='https://'+row['fastq_ftp'].split(';')[m]
            assert url.startswith('https://ftp.sra.ebi.ac.uk/vol1/fastq/')and url.endswith('/'+run+'_'+str(m+1)+'.fastq.gz')
            size=int(row['fastq_bytes'].split(';')[m])
            p=root/(run+'.fly.'+str(m+1))
            if not p.exists():
                with ThreadPoolExecutor(2)as pool:
                    z=b''.join(pool.map(lambda k:part(url,size,k),range(3 if run in RUNS else 2)))
                    p.write_bytes(z)
            h=hashlib.sha256(p.read_bytes()).hexdigest()
            if run in manifest:assert manifest[run][m]==h
            print(run,m+1,h,flush=True)

if __name__=='__main__':run(*sys.argv[1:])
