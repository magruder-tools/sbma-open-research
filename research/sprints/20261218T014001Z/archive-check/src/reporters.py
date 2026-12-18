"""Public-source diagnostic proxies only, no transcript sequences in results."""
from archive import *
import subprocess
REFS={'AR.fasta':'https://rest.ensembl.org/sequence/id/ENST00000374690?type=cds;content-type=text/x-fasta',
      'P10275.fasta':'https://rest.uniprot.org/uniprotkb/P10275.fasta',
      'P42212.fasta':'https://rest.uniprot.org/uniprotkb/P42212.fasta'}
def main(a):
    root=Path(__file__).resolve().parent
    exe=(a.inputs/'reporter_check').resolve()
    rec=[fetch(u,a.inputs/k) for k,u in REFS.items()]
    write(a.out/'marker_reference_inputs.tsv',rec)
    subprocess.run(['g++','-std=c++17','-O3',str(root/'reporter_check.cpp'),'-lz','-o',str(exe)],check=True)
    prefix=list(csv.DictReader((a.out/f'read_prefixes_R{a.mate}.tsv').open(),delimiter='\t'))
    f=a.inputs/f'reporter_R{a.mate}.tsv'
    with f.open('wb') as out:
        cmd=[str(exe),*[str(a.inputs/k) for k in REFS],str(a.inputs/'gencode.vM25.transcripts.fa.gz')]
        with subprocess.Popen(cmd,stdout=out,stdin=subprocess.PIPE) as proc:
            for i,r in enumerate(prefix):
                data=(a.inputs/r['name']).read_bytes()
                assert hashlib.sha256(data).hexdigest()==r['sha256']
                seq=zlib.decompressobj(31).decompress(data).split(b'\n')
                n=int(r['full_records']);assert n==(len(seq)-1)//4
                token=(str(i)+' ').encode()
                proc.stdin.write(b''.join(token+s+b'\n' for s in seq[1:4*n:4]))
            proc.stdin.close()
            if proc.wait()!=0:raise RuntimeError('Reporter check failed')
    rows=[]
    for row in csv.DictReader(f.open(),delimiter='\t'):
        q=prefix[int(row.pop('i'))]
        assert row['reads']==q['full_records']
        rows.append({'gsm':q['gsm'],'run':q['run'],**row})
    write(a.out/f'reporter_support_R{a.mate}.tsv',rows)
if __name__=='__main__':main(arguments())
