"""Public inputs for the GSE193539 crosswalk. Read-only access to small FASTQ prefixes."""
from pathlib import Path
import csv,gzip,hashlib,json,os,shutil,time,urllib.request,zlib
from concurrent.futures import ThreadPoolExecutor
import argparse
def arguments():
    parser=argparse.ArgumentParser()
    parser.add_argument('--inputs',type=Path,default=Path('inputs'))
    parser.add_argument('--out',type=Path,default=Path('results'))
    parser.add_argument('--prefix-mib',type=int,default=8)
    parser.add_argument('--mate',type=int,default=1,choices=[1,2])
    a=parser.parse_args()
    for p in (a.inputs,a.out):p.mkdir(parents=True,exist_ok=True)
    return a
GENCODE='https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M25/gencode.vM25.transcripts.fa.gz'
ENA='https://www.ebi.ac.uk/ena/portal/api/filereport?accession={}&result=read_run&fields=run_accession,experiment_accession,sample_accession,library_name,library_strategy,library_layout,read_count,base_count,instrument_model,first_public,fastq_md5,submitted_md5,submitted_ftp&format=tsv'
FASTQ='https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA796563&result=read_run&fields=run_accession,experiment_accession,sample_accession,library_name,fastq_ftp,fastq_aspera,fastq_md5,fastq_bytes&format=tsv'
GEO='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE193nnn/GSE193539/'
FILES={'fastq.tsv':FASTQ,'PRJNA796563.tsv':ENA.format('PRJNA796563'),'PRJNA914643.tsv':ENA.format('PRJNA914643'),
 '36186_S1.xlsx':'https://pmc-oa-opendata.s3.amazonaws.com/PMC9902531.1/41467_2023_36186_MOESM4_ESM.xlsx',
 'GSE193539_series_matrix.txt.gz':GEO+'matrix/GSE193539_series_matrix.txt.gz',
 'GSE193539_Raw_gene_counts_matrix.txt.gz':GEO+'suppl/GSE193539_Raw_gene_counts_matrix.txt.gz',
 'GSE193539_Normalized_gene_counts_matrix.txt.gz':GEO+'suppl/GSE193539_Normalized_gene_counts_matrix.txt.gz',
 'gencode.vM25.transcripts.fa.gz':GENCODE}
def fetch(url,p,n=None):
    if not p.exists():
        headers={'Accept-Encoding':'identity'}
        if n:headers['Range']=f'bytes=0-{n-1}'
        for it in range(4):
            try:
                req=urllib.request.Request(url,headers=headers)
                with urllib.request.urlopen(req,timeout=120) as r:
                    if n:
                        assert r.status==206 and r.headers['Content-Range'].startswith(f'bytes 0-{n-1}/')
                        data=r.read(n+1)
                        if len(data)!=n:raise OSError('Incomplete range')
                    else:data=r.read()
                break
            except OSError:
                if it==3:raise
                time.sleep(2**it)
        tmp=p.with_suffix('.part');tmp.write_bytes(data);tmp.replace(p)
    data=p.read_bytes()
    if n and len(data)!=n:raise ValueError('Unexpected length '+p.name)
    print('Verified input',p.name,len(data),flush=True)
    return dict(name=p.name,url=url,bytes=len(data),sha256=hashlib.sha256(data).hexdigest())
def write(f,rows):
    with f.open('w') as stream:
        w=csv.DictWriter(stream,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader();w.writerows(rows)
def getseq(a,row):
    mate=a.mate
    url='https://'+row['fastq_ftp'].split(';')[mate-1]
    run=row['run_accession']
    assert url.endswith(f'{run}_{mate}.fastq.gz')
    p=a.inputs/f'{run}_{mate}.{a.prefix_mib}MiB'
    rec=fetch(url,p,a.prefix_mib*1024**2)
    raw=zlib.decompressobj(31).decompress(p.read_bytes())
    parts=raw.split(b'\n')
    n=(len(parts)-1)//4
    pair=(parts[0].decode().split()[1].split(':'))
    assert parts[0].startswith(('@'+run+'.').encode())
    assert all(len(k)==151 for k in parts[1:4*n:4])
    assert all(len(k)==151 for k in parts[3:4*n:4])
    return {**rec,'gsm':row['library_name'],'run':run,'mate':mate,'full_records':n,
            'first_flowcell':pair[2],'first_lane':pair[3],'first_tile':pair[4]}
def main(a):
    with ThreadPoolExecutor(max_workers=3) as pool:
        jobs={name:pool.submit(fetch,url,a.inputs/name) for name,url in FILES.items()}
        jobs['fastq.tsv'].result()
        rows=sorted(csv.DictReader((a.inputs/'fastq.tsv').open(),delimiter='\t'),key=lambda z:z['library_name'])
        assert len(rows)==12
        seqs=list(pool.map(lambda r:getseq(a,r),rows))
        docs=[j.result() for j in jobs.values()]
    write(a.out/'inputs.tsv',docs)
    write(a.out/f'read_prefixes_R{a.mate}.tsv',seqs)
if __name__=='__main__':main(arguments())
