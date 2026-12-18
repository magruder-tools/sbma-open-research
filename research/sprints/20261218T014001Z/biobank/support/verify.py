"""Optional C++ cross-check. Uses only pinned numerical routines with an abstract integer fixture."""
import csv
from pathlib import Path
import hashlib
import os
import subprocess
import sys
import tempfile
from urllib.request import urlopen

here = Path(__file__).resolve().parent
with (here/'sources.tsv').open() as f:
    sources = {r['file']:r for r in csv.DictReader(f,delimiter='\t')}

sections = [('eh5_countsh',34,58), ('eh5_counts',34,60),
            ('eh5_commonh',35,41), ('eh5_common',62,79), ('eh5_fragh',37,62), ('eh5_frag',45,97), ('eh5_filter',29,103),
            ('eh5_str',38,101), ('eh5_oneh',37,56), ('eh5_one',38,179),
            ('eh5_writer',189,201), ('eh5_supp',32,48)]
def source_piece(name,start,end):
    row = sources[name]
    if len(sys.argv)>1:
        b=(Path(sys.argv[1])/name).read_bytes()
    else:
        with urlopen(row['url'],timeout=45) as response:
            b=response.read()
    if hashlib.sha256(b).hexdigest()!=row['sha256']:
        raise ValueError('Content differs for '+name)
    piece = '\n'.join(b.decode().splitlines()[start-1:end])
    if name=='eh5_fragh':
        # Replace hash-cache container only. No third-party pair hash required.
        piece = piece.replace('std::unordered_map<','std::map<')
    return piece

parts='\n'.join(source_piece(*s) for s in sections)
src=(here/'driver.cpp').read_text().replace('// CHECKED SECTIONS',parts)
with tempfile.TemporaryDirectory(dir='.') as tmp:
    exe=str(Path(tmp).resolve()/'probe')
    subprocess.run([os.environ.get('CXX','g++'),'-std=c++14','-O2','-x','c++','-','-o',exe],
                   input=src,text=True,check=True,env=dict(os.environ,TMPDIR=str(Path(tmp).resolve())))
    print('N partial ML low high source consistent_flank consistent_inrepeat',flush=True)
    subprocess.run([exe],check=True)
