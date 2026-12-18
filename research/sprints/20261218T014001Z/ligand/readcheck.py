"""P60d. Verify duplicated myotube controls in GEO and raw ENA prefixes.
Do not write reads or flow-cell names. Only summary comparisons are saved.
"""
from joint import *
from itertools import islice
import csv,time,requests
from collections import Counter
FIELDS=('run_accession,experiment_accession,sample_accession,sample_title,experiment_title,'
        'library_name,library_strategy,library_source,library_selection,library_layout,instrument_model,'
        'read_count,base_count,fastq_ftp,fastq_md5,fastq_bytes,sra_ftp,submitted_ftp')
PROJECTS={'222208':'PRJNA918601','245799':'PRJNA1029991'}
SIZE=1<<20
READS=10000


def retrieve(f,url,limit=None):
    if f.exists():return
    for attempt in range(5):
        h={'Accept-Encoding':'identity'}
        if limit:h['Range']='bytes=0-'+str(limit-1)
        try:
            with requests.get(url,headers=h,timeout=(20,90),stream=True) as r:
                r.raise_for_status()
                if limit:
                    assert r.status_code==206
                    assert r.headers['Content-Range'].startswith('bytes 0-'+str(limit-1)+'/')
                data=r.content
                if limit:assert len(data)==limit
                f.write_bytes(data)
            return
        except (requests.RequestException,AssertionError):
            if attempt==4:raise
            time.sleep(2**attempt)


def read_prefix(f,run,mate):
    # FASTQ names start with different accessions. Compare original
    # instrument coordinates after the space, independently of sequence.
    seq=[];coords=[];qualities=[];lane=set()
    with gzip.open(f,'rb') as stream:
        for j in range(READS):
            h,s,p,q=[row.rstrip() for row in islice(stream,4)]
            key,name=h.split()
            assert key==('@'+run+'.'+str(j+1)).encode()
            fields=name.split(b':')
            assert len(fields)==7 and name.endswith(('/'+str(mate)).encode())
            assert len(s)==len(q)==101 and p.startswith(b'+')
            lane.add(b':'.join(fields[:4]))
            coords.append(name[:-2]);seq.append(s);qualities.append(q)
    assert len(lane)==1 and len(set(coords))==READS
    return coords,seq,qualities,next(iter(lane))


def compare(a,b):
    return sum(x==y for x,y in zip(a,b,strict=True))


def audit(path,out,fetch):
    check(path,{**INPUT,**CYT},fetch)
    z,a=join(path,out)
    panel=a.set_index('sample')
    result=[];raw={};cross=[]
    for g,p in PROJECTS.items():
        f=path/'ena'/('ena_'+g+'.tsv')
        f.parent.mkdir(parents=True,exist_ok=True)
        if fetch:
            retrieve(f,'https://www.ebi.ac.uk/ena/portal/api/filereport?accession='+p+'&result=read_run&fields='+FIELDS+'&format=tsv')
        for row in csv.DictReader(f.open(),delimiter='\t'):
            gsm=row['library_name'];run=row['run_accession']
            assert panel.loc[gsm,'study']=='GSE'+g and row['experiment_accession']==panel.loc[gsm,'experiment']
            reads=int(row['read_count'])
            assert row['library_layout']=='PAIRED' and int(row['base_count'])==202*reads
            for i,part in enumerate(row['fastq_ftp'].split(';'),1):
                assert part.startswith('ftp.sra.ebi.ac.uk/vol1/fastq/')
                assert part.endswith('/'+run+'_'+str(i)+'.fastq.gz')
                file=path/'q'/(run+'_'+str(i)+'.gz')
                file.parent.mkdir(exist_ok=True,parents=True)
                if fetch:retrieve(file,'https://'+part,SIZE)
                assert file.stat().st_size==SIZE
                co,seq,qual,lane=read_prefix(file,run,i)
                raw[gsm,i]=co,seq,qual,lane
                result.append(dict(sample=gsm,run=run,mate=i,pairs=reads,checked=len(seq),
                    unique_qualities=len(set(b''.join(qual))),
                    prefix_sha256=sha256(file.read_bytes()).hexdigest(),
                    sequence_sha256=sha256(b'\n'.join(seq)).hexdigest(),
                    coord_sha256=sha256(b'\n'.join(co)).hexdigest()))
            assert raw[gsm,1][0]==raw[gsm,2][0]
    assert len(result)==len(raw)==24
    assert len(set(r[3] for r in raw.values()))==1
    for a1,a2 in combinations(sorted(panel.index),2):
        same=panel.loc[a1,'sha256']==panel.loc[a2,'sha256']
        for i in (1,2):
            r,s=raw[a1,i],raw[a2,i]
            n=compare(r[0],s[0])
            m=compare(r[1],s[1])
            cross.append(dict(first=a1,second=a2,mate=i,count_match=same,
                        same_coordinate=n,same_sequence=m,same_quality=compare(r[2],s[2]),
                        common_coordinate=len(set(r[0])&set(s[0]))))
            assert (n==m==READS)==same
    d=pd.DataFrame(cross)
    print(d[d.count_match].to_string(index=False))
    print('max among other libraries',d.loc[~d.count_match,['same_coordinate','same_sequence','common_coordinate']].max().to_dict())
    pd.DataFrame(result).sort_values(['sample','mate']).to_csv(out/'fastq_check.csv',index=False)
    d.to_csv(out/'paired_check.csv',index=False)


if __name__=='__main__':
    out=Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
    audit(Path(sys.argv[1]),out,'--fetch' in sys.argv)
