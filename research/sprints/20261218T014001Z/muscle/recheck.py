"""Independently recompute key 52-week effects and treatment permutations using Python's standard library."""
import csv,statistics as stat,math,sys,io,re,gzip,itertools,hashlib
from pathlib import Path
def verify(folder,results):
 rows=lambda path:list(csv.DictReader(open(path)))
 f=rows(results/'features.csv')
 ar=next(folder.glob('GSE305395_07587*csv.gz'))
 dat=list(csv.DictReader(gzip.open(ar,'rt')))
 col=list(dat[0].keys())[4:]
 assert col==['07587-ZY-'+str(j) for j in range(13,25)]
 for i,g in enumerate(['WT','AR113Q','ASO']):
  for j,c in enumerate(col[i*4:(i+1)*4]):
   s,=[s for s in (folder/'GSE305395.txt').read_text().split('^SAMPLE = ') if f'Library name: {c}\n' in s]
   assert f'!Sample_title = 52w-{g}{j+1}' in s
 use={'Slc6a8','Acta1','Ttn','Des','Gapdh','Chrng','Chrne','Ar'}|{x['symbol'] for x in f if int(x['rank'])<=25}
 d={x['external_gene_name']:[float(x[c]) for c in col] for x in dat if x['external_gene_name'] in use}
 assert len(d)==len(use)==sum(x['external_gene_name'] in use for x in dat)
 totals=[math.fsum(float(x[c]) for x in dat) for c in col]
 gm=[(x,math.exp(stat.fmean(math.log(float(x[c])) for c in col))) for x in dat if all(float(x[c])>0 for c in col)]
 # Match original median on log ratios, including even-sized middle pair.
 sizes=[math.exp(stat.median(math.log(float(x[c])/g) for x,g in gm)) for c in col]
 def gene(g,i):return math.log2(d[g][i]*1e6/totals[i]+.5)
 a={};a['gamma_epsilon']=[math.log2(d['Chrng'][i]+.5)-math.log2(d['Chrne'][i]+.5) for i in range(12)]
 for k in ('A','N'):
  a[k]=[math.fsum([int(r['sign'])*gene(r['symbol'],i)/25 for r in f if r['axis']==k and int(r['rank'])<=25]) for i in range(12)]
 a['A_minus_N']=[u-v for u,v in zip(a['A'],a['N'])]
 a['Slc6a8']=[gene('Slc6a8',i) for i in range(12)]
 a['Slc6a8_struct']=[gene('Slc6a8',i)-stat.fmean(gene(x,i) for x in ['Acta1','Ttn','Des']) for i in range(12)]
 a['Slc6a8_median']=[math.log2(d['Slc6a8'][i]/sizes[i]+.5) for i in range(12)]
 byarm={'WT':slice(0,4),'AR113Q':slice(4,8),'ASO':slice(8,12)}
 verified=0
 for r in rows(results/'contrasts.csv'):
  if r['study']!='ar52' or r['metric'] not in a:continue
  x=a[r['metric']][byarm[r['numerator']]];y=a[r['metric']][byarm[r['comparator']]]
  v=x+y
  dist=lambda i:stat.fmean(v[j] for j in i)-stat.fmean(v[j] for j in set(range(8))-set(i))
  effect=stat.mean(x)-stat.mean(y)
  extreme=sum(abs(dist(i))>=abs(effect)-1e-9 for i in itertools.combinations(range(8),4))
  assert abs(effect-float(r['delta']))<1e-7 and abs(extreme/70-float(r['exact_2s']))<1e-7
  verified+=1
 assert verified==21
 print(f'Checked {verified} contrasts and {verified} exact probabilities for the AR113Q 52-week study.')
if __name__=='__main__':verify(Path(sys.argv[1]),Path(sys.argv[2]))
