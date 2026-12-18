"""P60j/P63r. Target-locus realignment controls. No read or alignment is redistributed."""
from reference import *
from molecules import REPORTS,rc
from collections import Counter,defaultdict
import subprocess,tempfile,edlib

LOCI={'Eda':('eday','chrX',99973000,100404000,'b1530b4a5bd9de21f7a4de5293851baf5be4df4ed152f3e333e0f9361de2b02a'),
      'Uchl1':('uchy','chr5',66673000,66690000,'f5348398610e12e78f0877e056d5682d5ed9c9db4649698e5a02b5f1d5be4194')}


def locus(d,g,fetch=False):
    label,chrom,a,b,h=LOCI[g]
    p=d/(label+'.json')
    if fetch and not p.exists():
        url=f'https://api.genome.ucsc.edu/getData/sequence?genome=mm10;chrom={chrom};start={a};end={b}'
        r=requests.get(url,timeout=60);r.raise_for_status()
        p.write_bytes(r.content)
    x=json.loads(p.read_text())
    assert [x[k] for k in ['genome','chrom','start','end']]==['mm10',chrom,a,b]
    s=x['dna'].upper()
    assert len(s)==b-a and hashlib.sha256(s.encode()).hexdigest()==h
    return s


def models(d):
    kept={'Uchl1':'NM_011670','Eda':'NM_001177937'}
    with gzip.open(d/'mm10.gz','rt') as f:
        out={}
        for line in f:
            x=line.rstrip().split('\t')
            if x[1] not in kept.values():continue
            g=x[12];assert kept[g]==x[1] and x[3]=='+'
            coords=lambda k:list(map(int,x[k].rstrip(',').split(',')))
            out[g]=list(zip(coords(9),coords(10)))
    return out


def strings(d,fetch):
    genome={g:locus(d,g,fetch) for g in LOCI}
    mm=models(d)
    seq={g:''.join(genome[g][l-LOCI[g][2]:r-LOCI[g][2]] for l,r in mm[g]) for g in LOCI}
    assert seq['Eda']==fasta(d/'refdna.fa')[A2]
    lo=LOCI['Uchl1'][2]
    alt=genome['Uchl1'][66676322-lo:66676331-lo]
    v=seq['Uchl1'];n=mm['Uchl1'][0][1]-mm['Uchl1'][0][0]
    assert v[n:n+12]==genome['Uchl1'][66676435-lo:66676447-lo]
    seq['plusNine']=v[:n]+alt+v[n+12:]
    seq['skip']=v[:n]+v[n+12:]
    return genome,seq


def testset(d,run,seq):
    # Known local inputs allow a check on aligner behavior in the absence of sequencing errors.
    samples={k:[v] for k,v in seq.items()}
    samples['A1']=[fasta(d/'refdna.fa')[A1]]
    samples['A3']=[fasta(d/'refdna.fa')[A3]]
    r=json.load(gzip.open(d/(run+'.candidates.json.gz')))
    samples['observedU']=[s for _,_,_,s in r['Uchl1']]
    cds=seq['Eda'][175:1345]
    samples['observedE']=[s for _,_,_,s in r['Eda'] if edlib.align(cds,s,mode='HW',k=3)['editDistance']>=0]
    return samples


def parse(txt,names):
    fields=['mapped','first','localA2','joinedA2','canon1','canon2','bothU','plus9','skip','anySplit']
    calls={name:set() for name in names}
    for line in txt.splitlines():
        if line.startswith('@'):continue
        row=line.split('\t')
        flag=int(row[1])
        if flag&4 or flag&256 or flag&16:continue
        g=row[2]
        name=row[0]
        pos=int(row[3])-1+LOCI[g][2]
        c= calls[name]
        c.add('mapped')
        if flag&2048:c.add('anySplit')
        edges=set()
        for n,op in re.findall(r'([0-9]+)([A-Z=])',row[5]):
            n=int(n)
            if op=='N':edges.add((pos,pos+n+1))
            if op in ['D','N','M','=','X']:pos+=n
        if g=='Eda':
            first=(99976176,100309994) in edges
            chosen={(100392384,100395019),(100395143,100396905)}<=edges
            if first:c.add('first')
            if chosen:c.add('localA2')
            if first and chosen:c.add('joinedA2')
        if g=='Uchl1':
            first=(66676322,66676436) in edges
            second=(66676447,66676944) in edges
            if first:c.add('canon1')
            if second:c.add('canon2')
            if first and second:c.add('bothU')
            if (66676331,66676944) in edges:c.add('plus9')
            if (66676322,66676944) in edges:c.add('skip')
    result=[]
    for k in sorted(set(names.values())):
        keys=[n for n,g in names.items() if g==k]
        result.append([k,len(keys),*[sum(tag in calls[n] for n in keys) for tag in fields]])
    return fields,result


def exercise(d,run,genome,samples,exe):
    exe=str(Path(exe).resolve()) if '/' in exe else exe
    version=subprocess.check_output([exe,'--version'],text=True).strip()
    opts=[('default',[]),('large',['-G','500k']),('small',['-G','100k'])]
    with tempfile.TemporaryDirectory(dir=d) as h:
        t=Path(h)
        ref=t/'refs.fa'
        ref.write_text(''.join('>'+g+'\n'+s+'\n' for g,s in genome.items()))
        names={};reads=[]
        for k,v in samples.items():
            for s in v:
                tag='r'+str(len(names))
                names[tag]=k
                reads.append('>'+tag+'\n'+s+'\n')
        inq=t/'in.fa'
        inq.write_text(''.join(reads))
        rows=[]
        if not version.startswith('2.15-'):
            # Only annotate Uchl1, leaving Eda unassisted.
            bed=t/'coding.bed'
            es=models(d)['Uchl1']
            offset=LOCI['Uchl1'][2]
            start=es[0][0]-offset;end=es[-1][1]-offset
            bed.write_text('\t'.join(map(str,['Uchl1',start,end,'coding',0,'+',start,end,0,len(es),
                        ','.join(str(b-a) for a,b in es),','.join(str(a-es[0][0]) for a,b in es)]))+'\n')
            opts+=[('guided',['-G','500k','--junc-bed',str(bed)]),
                   ('strong',['-G','500k','--junc-bed',str(bed),'--junc-bonus','30'])]
        for label,params in opts:
            args=[exe,'-t','1','-ax','splice','-uf','--secondary=no','-C5',*params,str(ref),str(inq)]
            res=subprocess.run(args,check=True,capture_output=True,text=True)
            fields,vals=parse(res.stdout,names)
            for r in vals:rows.append([run,version,label,*r])
    return fields,rows


def rerun(d,exe,fetch,runs):
    sources(d,False,{'mm10.gz','refdna.fa'})
    genome,seq=strings(d,fetch)
    rows=[]
    for run in runs:
        samples=testset(d,run,seq)
        for e in exe:
            fields,values=exercise(d,run,genome,samples,e)
            rows.extend(values)
    return pd.DataFrame(rows,columns=['run','version','setting','model','n',*fields])


if __name__=='__main__':
    d,out=map(Path,sys.argv[1:3])
    runs=[r for r,h in REPORTS.values()]
    tab=rerun(d,sys.argv[3:5],'--fetch' in sys.argv,runs)
    out.mkdir(exist_ok=True,parents=True)
    tab.to_csv(out/'remap.csv',index=False)
