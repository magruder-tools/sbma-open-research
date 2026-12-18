"""P65d,i. Same project mouse studies. Two earlier stages and deeper held-out prefixes."""
import prefix,score
from prefix import Path,json,sys,re,csv,Counter
from replicate import configure


def early(d,fetch):
    prefix.study(d,fetch)
    m=(d/'GSE305395.txt').read_text()
    ena=list(csv.DictReader((d/'p65ena.tsv').open(),delimiter='\t'))
    out=[]
    for block in m.split('^SAMPLE = ')[1:]:
        gsm=block.splitlines()[0]
        title=re.search('!Sample_title = (.+)',block)[1]
        if title.startswith('52w-'):continue
        age,arm,i=re.fullmatch('(26w|5w)-(WT|AR113Q)([1-4])',title).groups()
        srx=re.search('!Sample_relation = SRA: .*term=(SRX[0-9]+)',block)[1]
        sample=re.search('!Sample_relation = BioSample: .*biosample/(SAMN[0-9]+)',block)[1]
        row,=[z for z in ena if z['experiment_accession']==srx]
        assert row['sample_accession']==sample and row['library_name']==gsm
        assert gsm+': '+title+' Mus musculus' in row['experiment_title']
        assert row['library_layout']=='PAIRED' and row['instrument_model']=='Illumina NovaSeq X'
        assert int(row['base_count'])==302*int(row['read_count'])
        out.append((age+'_'+arm,i,row))
    assert len({r['run_accession'] for a,i,r in out})==len(out)==15
    assert Counter(a for a,i,r in out)=={'26w_AR113Q':4,'26w_WT':4,'5w_WT':3,'5w_AR113Q':4}
    return sorted(out,key=lambda z:(-int(z[0].split('w')[0]),z[1],z[0]))


def run(d,p,stage,expected,prior=None):
    if stage=='earlier':
        configure(1000000,10,151)
        md=early(d,True)
    else:
        assert stage=='later'
        configure(3000000,29,151)
        md=sorted(prefix.study(d,True),key=lambda x:(x[1],x[0]))
    prefix.paths(d,True)
    prefix.region(d,'p65pln',True)
    prefix.analyze(d,p,True,expected,prior,md,score.automaton(d,[12]))


if __name__=='__main__':
    assert '--fetch' in sys.argv
    stage=sys.argv[3]
    run(*map(Path,sys.argv[1:3]),stage,json.loads((prefix.HERE/(stage+'.json')).read_text()) if stage=='earlier' else None)
