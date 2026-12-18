"""P65. Public mouse reference lookups, one-based closed intervals."""
from pathlib import Path
import hashlib,json,requests

REGIONS={
  'p65a1':('mm10','chr7',126445830,126447020,'456be19d69b1fd13fa9c4b9342bcc3e396ad8a23c5bda5fb7db7ca70624613b7'),
  'p65a2':('mm10','chr5',122453500,122457650,'c8d61d4f6b3f010f86600dfbb8d0d34c2d42fae0892920562e91d79765b4c27e'),
  'p65pln':('mm10','chr10',53337630,53346000,'bef4f8ca0154cf59f094a98f67deb56139c8e078ac4f273741e497b96130b8ab'),
  'p65pln9':('mm9','chr10',53057436,53065806,'bef4f8ca0154cf59f094a98f67deb56139c8e078ac4f273741e497b96130b8ab'),
  'p65clcn':('mm10','chr6',42291620,42299328,'7539bb15090e1986ffd9c0b5d0649349ee3576cf95436cb9aa6d8871558dae41'),
  'u5seq':('mm10','chr5',66676090,66677100,'3a773a1918044f61f05898e8ae57a3989bbb78e2dcb020578cded16fe3c343c4')
}


def region(d,key,fetch):
    genome,chrom,start,end,sha=REGIONS[key]
    p=d/(key+'.json')
    if not p.exists() and fetch:
        url=f'https://api.genome.ucsc.edu/getData/sequence?genome={genome};chrom={chrom};start={start};end={end}'
        r=requests.get(url,timeout=30)
        r.raise_for_status()
        p.write_bytes(r.content)
    rec=json.loads(p.read_text())
    assert [rec[k] for k in ['genome','chrom','start','end']]==[genome,chrom,start,end]
    s=rec['dna'].upper()
    assert len(s)==end-start and hashlib.sha256(s.encode()).hexdigest()==sha
    return s


def piece(d,key,fetch=False):
    start=REGIONS[key][2]
    s=region(d,key,fetch)
    def cut(a,b):
        assert start<a<=b<=start+len(s)
        return s[a-start-1:b-start]
    return cut


def reverse(s):return s.translate(str.maketrans('ACGT','TGCA'))[::-1]


def paths(d,fetch=False):
    x=piece(d,'p65a1',fetch)
    f=piece(d,'p65a2',fetch)
    a=piece(d,'u5seq',fetch)
    j=piece(d,'p65clcn',fetch)
    # Each tuple is in the positive genomic orientation, including minus-strand genes.
    return {
        'Atp2a1':(x(126445860,126446126),x(126446545,126446586),x(126446871,126446988)),
        'Atp2a2':(f(122453513,122454304),f(122457303,122457426),f(122457512,122457629)),
        'Atp2a2prox':(f(122456324,122457302),f(122457303,122457426),f(122457512,122457629)),
        'Uchl1':(a(66676091,66676322),a(66676436,66676447),a(66676944,66677072)),
        'Uchl1alternate':(a(66676091,66676322),a(66676323,66676331),a(66676944,66677072)),
        'Clcn1':(j(42291700,42291758),j(42292941,42293018),j(42294078,42294156)),
        'Clcn1alt':(j(42292941,42293018),j(42293444,42293522),j(42294078,42294156))}
