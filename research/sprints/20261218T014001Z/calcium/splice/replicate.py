"""P65g. Second mouse model. Study, equal-size prefixes and focused selection."""
from prefix import *
import prefix
import score
N2=2000000
PARTS2=16


def study2(c):
    hashes={'GSE221480.txt':'1e133736cabc08a47bcc62a11afddb44b54aac430c9a3e9d98b9421b0f1952c0',
            'ena_raw914643.tsv':'cb16bd9ba4da33e927fcab3faf83e190801ed736ba87c27bb6db5eeb4dce16a1'}
    c.mkdir(exist_ok=True,parents=True)
    for name,h in hashes.items():
        dest=c/name
        if not dest.exists():
            url=(GEO.replace('GSE305395','GSE221480') if name.endswith('txt') else ENA.replace('PRJNA1305455','PRJNA914643'))
            res=requests.get(url,timeout=90);res.raise_for_status();dest.write_bytes(res.content)
        if hashlib.sha256(dest.read_bytes()).hexdigest()!=h:
            assert name.endswith('tsv') and hashlib.sha256(b''.join(sorted(dest.read_bytes().splitlines(True)))).hexdigest()=='b837f9cd92f46a89c0f046373781dd00a1c924b5890af1ddfed9bf506fff4832'
    m=(c/'GSE221480.txt').read_text()
    ena=list(csv.DictReader((c/'ena_raw914643.tsv').open(),delimiter='\t'))
    out=[]
    for block in m.split('^SAMPLE = ')[1:]:
        gsm=block.splitlines()[0]
        title=re.search('!Sample_title = (.+)',block)[1]
        arm,age,i=re.fullmatch('Muscle (WT|AR100Q) ([12])months? Rep([1-4])',title).groups()
        assert 'genotype: '+arm in block and 'age: '+age+' Month' in block
        assert 'skeletal muscle (quadriceps)' in block
        srx=re.search('!Sample_relation = SRA: .*term=(SRX[0-9]+)',block)[1]
        sample=re.search('!Sample_relation = BioSample: .*biosample/(SAMN[0-9]+)',block)[1]
        row,=[z for z in ena if z['experiment_accession']==srx]
        assert row['sample_accession']==sample and row['library_name']==gsm
        assert row['sample_title']==title and gsm+': '+title+' Mus musculus' in row['experiment_title']
        assert row['library_layout']=='PAIRED' and row['instrument_model']=='Illumina NovaSeq 6000'
        assert int(row['base_count'])==202*int(row['read_count'])
        out.append((age+'m_'+arm,i,row))
    assert len({r['run_accession'] for a,i,r in out})==len(out)==15
    assert Counter(a for a,i,r in out)=={'2m_AR100Q':3,'1m_AR100Q':4,'1m_WT':4,'2m_WT':4}
    return sorted(out,key=lambda z:(-int(z[0][0]),z[1],z[0]))


def configure(n,parts,length):
    prefix.LENGTH=length
    prefix.N=n
    prefix.PARTS=parts
    score.N=n


def run(d,c,p,expected,prior=None):
    configure(N2,PARTS2,101)
    md=study2(c)
    paths(d,True)
    region(d,'p65pln',True)
    analyze(d,p,True,expected,prior,md,score.automaton(d,[12]))


if __name__=='__main__':
    if '--fetch' in sys.argv:
        run(*map(Path,sys.argv[1:4]),json.loads((HERE/'second.json').read_text()))
