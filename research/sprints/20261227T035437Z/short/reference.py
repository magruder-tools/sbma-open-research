"""Check reference protein numbering and cross-species alignment for AR-A.
No sample sequences or designed sequences are used or emitted.
"""
import csv,hashlib,gzip,itertools,sys,re
from pathlib import Path
from urllib.request import urlopen
from array import array

HERE=Path(__file__).resolve().parent
REF=[
 ('human','GRCh38','ENST00000374690.9','ENSP00000363822.3'),
 ('mouse','GRCm39','ENSMUST00000052837.9','ENSMUSP00000052648.8'),
 ('mouse','GRCm38','ENSMUST00000052837.8','ENSMUSP00000052648.7')]


def write(out,name,rows):
    out.mkdir(exist_ok=True,parents=True)
    with (out/(name+'.csv')).open('w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def read(folder):
    files={}
    folder.mkdir(exist_ok=True,parents=True)
    with (HERE/'references.tsv').open() as f:
        for r in csv.DictReader(f,delimiter='\t'):
            path=folder/r['file']
            if not path.exists():
                with urlopen(r['url'],timeout=200) as s:
                    b=s.read(int(r['bytes'])+1)
                assert hashlib.sha256(b).hexdigest()==r['sha256']
                path.write_bytes(b)
            with path.open('rb') as s:
                assert hashlib.file_digest(s,'sha256').hexdigest()==r['sha256']
            files[path.name]=path
    return files


def record(files,build,group,id):
    path,=[f for k,f in files.items() if '.'+build+'.'+group+'.' in k]
    with gzip.open(path,'rt') as f:
        blocks=itertools.groupby(f,lambda line:line.startswith('>'))
        for k,head in blocks:
            assert k
            header=next(head)
            seq=next(blocks)[1]
            if header.split()[0]!='>'+id:continue
            assert re.search(r' gene_symbol:Ar ',header,re.I)
            assert ' transcript_biotype:protein_coding ' in header
            return header,''.join(l.strip() for l in seq)
    raise ValueError(id)


def translate(cds):
    # Standard nuclear genetic code, codons ordered T,C,A,G at each position.
    letters='FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
    code=dict(zip(map(''.join,itertools.product('TCAG',repeat=3)),letters,strict=True))
    return ''.join(code[cds[j:j+3]] for j in range(0,len(cds),3))


def align(x,y,match,miss,gap):
    # Global alignment. Use forward and reversed tables to test every optimal
    # alignment instead of trusting an arbitrary path through a homopolymer.
    dp=[array('i',(gap*j for j in range(len(y)+1)))]
    for i,a in enumerate(x,1):
        prev=dp[-1]
        now=array('i',[gap*i])
        for j,b in enumerate(y,1):
            q=prev[j-1]+(match if a==b else miss)
            now.append(max(q,prev[j]+gap,now[-1]+gap))
        dp.append(now)
    return dp


def mappings(x,y,i,m,u,g):
    fw=align(x,y,m,u,g)
    rw=align(x[::-1],y[::-1],m,u,g)
    score=fw[-1][-1]
    assert score==rw[-1][-1]
    found=[]
    for j in range(len(y)+1):
        if fw[i-1][j]+g+rw[len(x)-i][len(y)-j]==score:found.append('gap')
        if j==0:continue
        value=m if x[i-1]==y[j-1] else u
        if fw[i-1][j-1]+value+rw[len(x)-i][len(y)-j]==score:found.append(str(j))
    return sorted(set(found))


def run(folder,out):
    source=read(folder)
    rows=[]
    sequences={}
    for species,build,t,p in REF:
        h,v=record(source,build,'pep',p)
        assert ' transcript:'+t+' ' in h
        assert v.startswith('M')
        sequences[build]=v
        second=v.index('M',1)+1
        verified=False
        if build!='GRCm38':
            _,c=record(source,build,'cds',t)
            assert translate(c)==v+'*'
            verified=True
        rows.append(dict(species=species,assembly=build,transcript=t,protein=p,full_length=len(v),
                second_methionine=second,remaining_including_M=len(v)-second+1,
                longest_Q_before_second_M=max(map(len,re.findall('Q+',v[:second-1]))),CDS_verified=verified))
    print(rows)
    write(out,'numbering',rows)
    assert sequences['GRCm38']==sequences['GRCm39']
    x=sequences['GRCh38']
    y=sequences['GRCm39']
    q=[]
    assert mappings('AXX','AX',2,2,-1,-2)==['2','gap']
    for m,u,g in [(2,-1,-2),(1,-1,-1),(2,-2,-4),(3,-1,-5)]:
        ai=x.index('M',1)+1
        bj=y.index('M',1)+1
        opts=mappings(x,y,ai,m,u,g)
        rev=mappings(y,x,bj,m,u,g)
        q.append(dict(match=m,mismatch=u,gap=g,human_pos=ai,
                      all_mouse_destinations='|'.join(opts),mouse_pos=bj,all_human_destinations='|'.join(rev)))
    write(out,'alignment',q)
    print(q)


if __name__=='__main__':
    if not __debug__:raise ValueError('Keep assertions enabled')
    run(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else HERE/'results')
