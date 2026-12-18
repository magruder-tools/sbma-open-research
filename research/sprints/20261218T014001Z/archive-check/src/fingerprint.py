"""Compile and run a transcriptome-only diagnostic fingerprint on public FASTQ prefixes."""
from archive import *
import subprocess
def main(a):
    root=Path(__file__).resolve().parent
    exe=(a.inputs/'read_fingerprint').resolve()
    subprocess.run(['g++','-std=c++17','-O3',str(root/'read_fingerprint.cpp'),'-lz','-o',str(exe)],check=True)
    prefix=list(csv.DictReader((a.out/f'read_prefixes_R{a.mate}.tsv').open(),delimiter='\t'))
    f=a.inputs/f'fingerprint_R{a.mate}.tsv'
    with f.open('wb') as out:
        with subprocess.Popen([str(exe),str(a.inputs/'gencode.vM25.transcripts.fa.gz')],stdout=out,stdin=subprocess.PIPE) as proc:
            for i,r in enumerate(prefix):
                data=(a.inputs/r['name']).read_bytes()
                assert hashlib.sha256(data).hexdigest()==r['sha256']
                raw=zlib.decompressobj(31).decompress(data)
                n=int(r['full_records'])
                records=raw.split(b'\n')
                assert n==(len(records)-1)//4
                token=(str(i)+' ').encode()
                proc.stdin.write(b''.join(token+s+b'\n' for s in records[1:4*n:4]))
                del records,raw
            proc.stdin.close()
            if proc.wait()!=0:raise RuntimeError('Fingerprint failed')
    print('Diagnostic counts',f)
if __name__=='__main__':main(arguments())
