# Reuse the public reader with three offsets matching the deposited 50 bp single-end reads.
# Generate the C++ change locally to keep the gene lookup identical to the previous analysis.
from pathlib import Path
import subprocess as sp,gzip,csv,sys
p=Path(__file__).resolve().parents[2]/'archive-check'/'src'/'read_fingerprint.cpp'
s=p.read_text().replace('GSE193539','GSE230546').replace('(shortread?101:131)','50').replace('shortread?4:20','0').replace('shortread?35:60','9').replace('shortread?66:100','19').replace('1600000','9000000').replace('4700000','14000000')
Path('reads50.cpp').write_text(s)
sp.run(['g++','-std=c++17','-O3','reads50.cpp','-o','reads50','-lz'],check=True)
manifest=list(csv.DictReader(open('enaLsdreads.tsv'),delimiter='\t'))
assert len(manifest)==8
for rep in [0,1]:
 with open(f'block{rep+1}.tsv','wb') as dst:
  with sp.Popen(['./reads50','gencode.vM25.transcripts.fa.gz'],stdin=sp.PIPE,stdout=dst) as pr:
   for j,m in enumerate(manifest):
    assert m['id']==f'MLVQ{45+j}'
    with gzip.open(m['name'],'rb') as f:
     for i in range((rep+1)*900000):
      h,r,a,q=f.readline(),f.readline(),f.readline(),f.readline()
      assert h.startswith(b'@'+m['name'].split('.')[0].encode()+b'.') and a.startswith(b'+') and len(r)==len(q)==51
      if i>=rep*900000: pr.stdin.write(str(j).encode()+b' '+r)
    print(j+45, i+1,flush=True)
  assert pr.returncode==0
