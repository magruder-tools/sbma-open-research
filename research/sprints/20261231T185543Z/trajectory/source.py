"""Input authentication and output shared by the E-MTAB reanalyses. Python >= 3.11."""
from pathlib import Path
from functools import lru_cache
import csv, hashlib, sys, time, urllib.request
import pandas as pd

BASE=Path(__file__).resolve().parent
def sources(which='sources'):
    assert which in ('sources','maturation','pathways','independent')
    return list(csv.DictReader((BASE/(which+'.tsv')).open(),delimiter='\t'))

@lru_cache(None)
def checked(folder,name):
    r,=[x for which in ['sources','maturation','pathways','independent'] for x in sources(which) if x['file']==name]
    f=Path(folder)/name
    with f.open('rb') as stream:
        assert hashlib.file_digest(stream,'sha256').hexdigest()==r['sha256'],name
    return f

def save(out,table,rows):
    d=Path(out)
    d.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(rows).to_csv(d/(table+'.csv'),index=False,float_format='%.10g',lineterminator='\n')

def fetch(folder,which='sources'):
    """Exact byte replay. ENA can reorder output and editable records can change."""
    folder=Path(folder)
    folder.mkdir(parents=True,exist_ok=True)
    unexpected=[]
    for r in sources(which):
        name=r['file']
        assert Path(name).name==name
        f=folder/name
        if not f.exists():
            assert r['url'].startswith(('https://www.ebi.ac.uk/','https://ftp.ebi.ac.uk/',
                 'https://www.informatics.jax.org/downloads/reports/', 'https://ftp.ncbi.nlm.nih.gov/geo/',
                 'https://www.ncbi.nlm.nih.gov/geo/download/','https://ftp.ncbi.nlm.nih.gov/gene/',
                 'https://ftp.ensembl.org/pub/','https://pmc-oa-opendata.s3.amazonaws.com/',
                 'https://reactome.org/ContentService/'))
            with urllib.request.urlopen(r['url'],timeout=90) as response:
                data=response.read(int(r['bytes'])+1)
            if hashlib.sha256(data).hexdigest()!=r['sha256']:
                unexpected.append(name)
                print('Changed response, inspect current public record',name)
            else:
                f.write_bytes(data)
            time.sleep(.6)
        if f.exists():
            checked(folder,name)
    assert not unexpected,unexpected

if __name__=='__main__':
    fetch(*sys.argv[1:])
