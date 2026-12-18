"""Compare complete translations for mouse Eda in Ensembl 102 against curated UniProt entries. No sequences redistributed."""
import sys,hashlib,gzip,json,pandas as pd,re
from pathlib import Path
R=Path(__file__).resolve().parent;I=R/'inputs';src=Path(sys.argv[1])
def digest(s):return hashlib.sha256(s.encode()).hexdigest()
out=[];refs={}
for label,id in [('A1','O54693'),('A2','O54693-2'),('A3','O54693-3')]:
 path=src/(id+'.json')
 if path.is_file():
  z=json.loads(path.read_text());assert not z['text_head_truncated']
  fa=z['text_head']
 else:fa=(src/(id+'.fasta')).read_text()
 assert fa.startswith('>sp|'+id+'|')
 s=''.join(fa.splitlines()[1:]);refs[label]=s
 out.append([label,id,len(s),digest(s)])
assert list(map(len,refs.values()))==[391,389,386]
pd.DataFrame(out,columns=['isoform','uniprot','aa','protein_sha256']).to_csv(I/'isoform_refs.csv',index=False)
M={};hit=False
for line in gzip.open(src/'pep102.gz','rt'):
 if line.startswith('>'):
  hit='gene:ENSMUSG00000059327.' in line
  if hit:
   key=(line.split()[0][1:],line.split('transcript:')[1].split()[0]);M[key]=''
 elif hit:M[key]+=line.strip()
t=pd.read_csv(I/'followup_map.csv').query("gene=='Eda'").copy()
out=[]
for k,s in M.items():
 name=k[1].split('.')[0]; assert name in set(t.transcript)
 out.append([name,k[1],k[0],len(s),digest(s),next((a for a,b in refs.items() if b==s),'other')])
z=pd.DataFrame(out,columns='transcript versioned peptide aa protein_sha256 exact_match'.split())
t=t.merge(z,on='transcript',how='left',validate='1:1');t.exact_match=t.exact_match.fillna('no translation in peptide FASTA')
print(t[['transcript','aa','exact_match']].to_string(index=False))
t.to_csv(I/'isoform_map.csv',index=False)
