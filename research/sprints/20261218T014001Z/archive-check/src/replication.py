"""Process additional, non-overlapping RNA records and separate GSE221480 same-model controls."""
from archive import *
from reporters import REFS
from collections import defaultdict
import subprocess
def design(a):
    group={}
    for acc in ['GSE193539','GSE221480']:
        with gzip.open(a.inputs/f'{acc}_series_matrix.txt.gz','rt') as f:
            data=[row for row in csv.reader(f,delimiter='\t') if row]
        meta={k:v for k,*v in data}
        attr={v[0].split(': ')[0]:[item.split(': ',1)[1] for item in v] for k,*v in data if k=='!Sample_characteristics_ch1'}
        for i,gsm in enumerate(meta['!Sample_geo_accession']):
            if acc=='GSE221480':
                key=attr['age'][i][0]+'mo_'+attr['genotype'][i]
            else:key={'no':'WT','Saline':'AR100Q','amiR LSD1 + PRMT6':'amiR'}[attr['treatment'][i]]
            group[gsm]=(acc,key)
    return group
def stream(prefix,rows,a,pipe,skip_first):
    first=int(rows[0]['cumulative_complete_reads']) if skip_first else 0
    ordinal=0;extra=b'';engine=zlib.decompressobj(31)
    for q in rows:
        data=(a.inputs/q['filename']).read_bytes()
        assert hashlib.sha256(data).hexdigest()==q['sha256']
        chunk=extra+engine.decompress(data)
        pieces=chunk.split(b'\n')
        n=(len(pieces)-1)//4
        extra=b'\n'.join(pieces[4*n:])
        assert n+ordinal==int(q['cumulative_complete_reads'])
        assert pieces[0].startswith(('@'+q['run']+'.').encode())
        assert all(len(s)==int(q['read_length']) for s in pieces[1:4*n:4])
        if ordinal>=first:
            pipe.write(b''.join(prefix+s+b'\n' for s in pieces[1:4*n:4]))
        ordinal+=n
    return ordinal-first
def main(a,shard=None):
    root=Path(__file__).resolve().parent
    exe=(a.inputs/'reporter_deeper').resolve()
    subprocess.run(['g++','-std=c++17','-O3',str(root/'reporter_check.cpp'),'-lz','-o',str(exe)],check=True)
    batches=defaultdict(list)
    for row in csv.DictReader((a.out/'replication_ranges.tsv').open(),delimiter='\t'):
        batches[row['gsm']].append(row)
    labels=design(a)
    if shard is None:
        if len(batches)!=27:raise ValueError('Wait until the input downloader completes')
        suffix=''
    else:
        batches={k:v for k,v in batches.items() if k in shard}
        assert len(batches)==len(shard)
        suffix='_'+str(shard[0])
    table=a.inputs/('replication_counts'+suffix+'.tsv')
    meta=[]
    with table.open('wb') as f:
        cmd=[str(exe),*[str(a.inputs/k) for k in REFS],str(a.inputs/'gencode.vM25.transcripts.fa.gz')]
        with subprocess.Popen(cmd,stdout=f,stdin=subprocess.PIPE) as proc:
            for i,gsm in enumerate(sorted(batches)):
                series,group=labels[gsm]
                primary=series=='GSE193539'
                rows=sorted(batches[gsm],key=lambda q:int(q['start_byte']))
                assert len(rows)==(5 if primary else 1)
                n=stream((str(i)+' ').encode(),rows,a,proc.stdin,primary)
                print(gsm,group,n,flush=True)
                meta.append(dict(series=series,gsm=gsm,arm=group,run=rows[0]['run'],
                       read_length=rows[0]['read_length'],skipped=int(rows[0]['cumulative_complete_reads']) if primary else 0,
                       checked=n))
            proc.stdin.close()
            if proc.wait()!=0:raise RuntimeError('Aggregate expression check failed')
    out=[]
    for row in csv.DictReader(table.open(),delimiter='\t'):
        m=meta[int(row.pop('i'))]
        assert int(row.pop('reads'))==m['checked']
        out.append({**m,**row})
    write(a.out/('replication_markers'+suffix+'.tsv'),out)
if __name__=='__main__':main(arguments())
