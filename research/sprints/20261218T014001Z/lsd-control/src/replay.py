"""Recalculate using only public files. Specify a scratch directory."""
import argparse,csv,hashlib,os,subprocess as sp,sys
from pathlib import Path
root=Path(__file__).resolve().parents[1]
src=root/'src'
res=root/'results'
sys.path.insert(0,str(root.parent/'archive-check'/'src'))
from archive import fetch

def records(name):
    with open(res/name) as f:
        return list(csv.DictReader(f,delimiter='\t'))

def inputs(files):
    for r in files:
        p=Path(r['name'])
        assert p.name==r['name'] and r['url'].startswith('https://')
        n=int(r['bytes']) if r['name'].endswith('MiB') else None
        fetch(r['url'],p,n)
        content=p.read_bytes()
        if p.name=='cre.fa':
            content=''.join(content.decode().splitlines()[1:]).encode()
        if p.name=='GSE230546.samples.txt':
            if hashlib.sha256(content).hexdigest()!=r['sha256']:
                print('GEO record hash changed. Confirm the crosswalk and study fields.')
        else:
            assert len(content)==int(r['bytes']) and hashlib.sha256(content).hexdigest()==r['sha256'],p.name

def record_check(ranges):
    rows=Path('GSE230546.samples.txt').read_text().split('^SAMPLE = ')[1:]
    assert len(rows)==len(ranges)==8
    for j,(t,r) in enumerate(zip(rows,ranges)):
        label=('Control rep'+str(j+1)) if j<4 else ('LSD1skm-/- rep'+str(j-3))
        assert t.startswith('GSM'+str(7226653+j)+'\n')
        assert '!Sample_title = MLVQ'+str(45+j)+'\n' in t
        assert '!Sample_description = '+label+'\n' in t
        assert r['experiment'] in t and r['id']=='MLVQ'+str(45+j)
        assert 'GSE230546' in t
    print('Eight accession and sample-description checks passed.')

def run(file,*args):
    sp.run([sys.executable,'-B',str(src/file),*args],check=True)

def main():
    a=argparse.ArgumentParser()
    a.add_argument('scratch',type=Path)
    a.add_argument('--reads',action='store_true',help='Inspect 384 MiB of compressed RNA data and the mouse reference')
    a.add_argument('--fits',action='store_true',help='Fit two contrasts using PyDESeq2')
    o=a.parse_args()
    p=o.scratch.resolve()
    assert root!=p and root not in p.parents
    p.mkdir(parents=True,exist_ok=True)
    os.chdir(p)
    out=p/'checked'
    out.mkdir(exist_ok=True)
    ranges=records('archive_ranges.tsv')
    sources=records('sources.tsv')
    inputs(sources if o.reads else sources[:3])
    record_check(ranges)
    run('heat.py',str(out))
    run('processed.py',str(out))
    expected=['alignment','counts']
    if o.reads:
        inputs(ranges)
        Path('enaLsdreads.tsv').write_bytes((res/'archive_ranges.tsv').read_bytes())
        run('finger50.py')
        run('audit_match.py',str(out))
        run('project.py',str(out))
        sp.run(['g++','-std=c++17','-O3',str(src/'driver.cpp'),'-o','driver','-lz'],check=True)
        with open(out/'driver.csv','w') as f:
            sp.run(['./driver','cre.fa','gencode.vM25.transcripts.fa.gz',*[r['name'] for r in ranges]],stdout=f,check=True)
        expected+=['identity','panels','target','projection','driver']
    if o.fits:
        run('approx.py',str(out))
        expected+=['contrasts','examples']
    for k in expected:
        n=k+'.csv'
        if (out/n).read_bytes()==(res/n).read_bytes():
            print('Matched',n)
        else:
            import pandas as pd
            pd.testing.assert_frame_equal(pd.read_csv(out/n),pd.read_csv(res/n),rtol=1e-6,atol=1e-10)
            print('Matched to numerical tolerance',n)
if __name__=='__main__':main()
