"""H10a. Local read evidence from public mouse RNA prefixes. No sequences are output for redistribution."""
from pathlib import Path
import csv,sys,re,json,hashlib,gzip,itertools
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'calcium'/'splice'))
import prefix
import ahocorasick
MM='Mus_musculus.GRCm38.cdna.all.fa.gz'
def mrna(root):
    ref=''.join((root/'arh.fa').read_text().splitlines()[1:])
    assert [ref[s:s+3]for s in [1517,1919]]==['AAG','AAA']
    buf=[]
    on=False
    with gzip.open(root/MM,'rt')as f:
        for l in f:
            if on and l.startswith('>'):break
            if l.startswith('>ENSMUST00000052837.8 '):on=True
            elif on:buf.append(l.strip())
    mm=''.join(buf)
    assert len(mm)>2700
    return ref,mm
def reverse(s):
    return s.translate(str.maketrans('ACGT','TGCA'))[::-1]
def screen(root):
    human,mouse=mrna(root)
    a=ahocorasick.Automaton(ahocorasick.STORE_INTS)
    words=set()
    for s in [human,mouse]:
        for j in range(len(s)-19):
            w=s[j:j+20]
            if len(set(w))>=3:words.add(w)
    for i in [1517,1919]:
        for cod in itertools.product('ACGT',repeat=3):
            w=human[i-10:i]+''.join(cod)+human[i+3:i+13]
            words.add(w)
    for w in words:
        a.add_word(w,1)
        a.add_word(reverse(w),1)
    a.make_automaton()
    return a
def run(root,dest):
    root,dest=map(Path,[root,dest])
    dest.mkdir(exist_ok=True,parents=True)
    rows=list(csv.DictReader((root/'cen.tsv').open(),delimiter='\t'))
    a=screen(root)
    prefix.PARTS=38
    prefix.N=3000000
    prefix.LENGTH=101
    man=Path(__file__).parent/'sites.json'
    prior=json.loads(man.read_text())if man.exists()else {}
    for n in range(1,4):
        for group in ['MUT','KRKR']:
            row,=[r for r in rows if r['sample_title']==group+'_'+str(n)]
            r=row['run_accession']
            if (dest/(r+'.info.json')).exists():
                if r in prior:assert json.loads((dest/(r+'.info.json')).read_text())[0]==prior[r]
                continue
            z=prefix.get(row,root/'csmall'/(r+'.1'))
            prefix.parse(z,row,a,dest,prior.get(r))
            del z
if __name__=='__main__':run(*sys.argv[1:])
