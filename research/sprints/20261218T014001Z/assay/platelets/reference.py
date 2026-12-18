"""Retrieve aggregate population linkage from Ensembl, one cache file per sentinel."""
from pathlib import Path
from lxml import etree
import sys,json,requests,concurrent.futures,hashlib
POP='1000GENOMES:phase_3:EUR'


def sentinels(file):
    g=etree.parse(str(file)).find('.//table-wrap[@id="T1"]')
    r=[[''.join(x.itertext()).strip() for x in tr]for tr in g.iter('tr')][1:]
    assert len(r)==85 and all(a[2].startswith('rs') for a in r)
    return sorted(set(a[2]for a in r))


def url(rs):
    return f'https://rest.ensembl.org/ld/human/{rs}/{POP}?r2=0.8;window_size=500;content-type=application/json'


def get(item):
    folder,rs=item
    file=folder/(rs+'.json')
    try:
        if file.exists():raw=file.read_bytes()
        else:
            r=requests.get(url(rs),timeout=25)
            if r.status_code!=200:return rs,r.status_code
            raw=r.content
        obj=json.loads(raw)
        assert isinstance(obj,list)and all(v['population_name']==POP and
             rs in [v['variation1'],v['variation2']] for v in obj)
        if not file.is_file():file.write_bytes(raw)
        return rs,len(obj),hashlib.sha256(raw).hexdigest()
    except Exception as e:
        return rs,type(e).__name__


if __name__=='__main__':
    s=sentinels(sys.argv[1])
    d=Path(sys.argv[2])
    d.mkdir(exist_ok=True)
    with concurrent.futures.ThreadPoolExecutor(2)as p:
        for row in p.map(get,[(d,k)for k in s]):print(*row,flush=True)
