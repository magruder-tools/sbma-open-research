"""Select prespecified genes from GSE221480 Salmon files and the submitter's Ensembl release."""
import io,gzip,tarfile,re,sys,hashlib
from pathlib import Path
import pandas as pd
R=Path(__file__).resolve().parent; I=R/'inputs';src=Path(sys.argv[1])
targets='Eda2r Tnfrsf12a Eda Tnfsf12 Edar Rgma Ar Fas Nfkb2 Map3k14 Relb Myog Fbxo32 Trim63'.split()
mapping={}
for l in gzip.open(src/'m102.gz','rt'):
 if '\ttranscript\t' not in l: continue
 tags=dict(re.findall(r'(\w+) "([^"]+)"',l.split('\t')[8]))
 if tags.get('gene_name') not in targets:continue
 t=tags['transcript_id']; assert t not in mapping
 mapping[t]=(tags['gene_name'],tags['gene_id'])
assert set(q[0] for q in mapping.values())==set(targets)
assert len(set(q[1] for q in mapping.values()))==len(targets)
meta={}
for s in (src/'hold2').read_text().split('^SAMPLE = ')[1:]:
 gsm=s.splitlines()[0];g=re.search('genotype: (.+)',s)[1];a=int(re.search('age: ([12])',s)[1])
 title=re.search('!Sample_title = (.+)',s)[1]
 assert f'Muscle {g} {a}month' in title and 'quadriceps' in s
 meta[gsm]=(g,a,title,re.search('!Sample_supplementary_file_1 = (.+)',s)[1].split('/')[-1])
assert len(meta)==15
out=[];info=[]
with tarfile.open(src/'hold5') as archive:
 assert set(archive.getnames())=={z[3] for z in meta.values()}
 for name in sorted(archive.getnames()):
  gsm=name.split('_')[0];g,a,title,f=meta[gsm]
  assert name==f and name.split('_')[1]==g.replace('AR','') and name.split('_')[2]==('1M' if a==1 else 'sal')
  inner=tarfile.open(fileobj=io.BytesIO(archive.extractfile(name).read()))
  path,=[k for k in inner.getnames() if k.endswith('/quant.sf')]
  buf=inner.extractfile(path).read()
  dat=pd.read_csv(io.BytesIO(buf),sep='\t').set_index('Name')
  assert dat.index.is_unique and abs(dat.TPM.sum()-1e6)<1
  info.append([gsm,g,a,title,name,len(dat),dat.NumReads.sum(),len(set(mapping)-set(dat.index)),hashlib.sha256(buf).hexdigest()])
  for t,(gene,ens) in mapping.items():
   if t in dat.index:
    row=dat.loc[t];out.append([gsm,g,a,gene,ens,t,row.TPM,row.NumReads])
pd.DataFrame(out,columns='gsm genotype months gene ensembl transcript TPM reads'.split()).to_csv(I/'followup_values.csv',index=False)
pd.DataFrame(info,columns='gsm genotype months title filename n_transcripts total_reads absent_target_transcripts quant_hash'.split()).to_csv(I/'followup_design.csv',index=False)
pd.DataFrame([[t,*x] for t,x in mapping.items()],columns=['transcript','gene','ensembl']).to_csv(I/'followup_map.csv',index=False)
