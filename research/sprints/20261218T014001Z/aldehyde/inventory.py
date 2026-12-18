"""P57e. Verify accession and raw member counts. No individual output."""
from pathlib import Path
import sys,gzip,re,tarfile,requests


def main(folder):
    text=gzip.open(folder/'GSE122261.txt.gz','rt').read()
    series=set(re.findall(r'!Series_sample_id = (GSM[0-9]+)',text))
    matrix=gzip.open(folder/'GSE122261_series_matrix.txt.gz','rt')
    q=next(row for row in matrix if row.startswith('!Sample_geo_accession'))
    assert set(re.findall('GSM[0-9]+',q))==series
    f=folder/'GSE122261_RAW.tar'
    if f.is_file():archive=tarfile.open(f,'r|')
    else:
        uri='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE122nnn/GSE122261/suppl/GSE122261_RAW.tar'
        src=requests.get(uri,stream=True,timeout=90)
        src.raise_for_status()
        archive=tarfile.open(mode='r|',fileobj=src.raw,bufsize=512*512)
    with archive as z:
        files=[(m.name,m.size)for m in z if m.isfile()]
    assert len(series)==len(files)==12
    assert set(a.split('_')[0]for a,b in files)==series
    print(len(series),sum(b for a,b in files),len(files))
    assert sum(b for a,b in files)==289335099


if __name__=='__main__':main(Path(sys.argv[1]))
