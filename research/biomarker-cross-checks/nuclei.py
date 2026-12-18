"""Two checks kept separate. Public matrices and authors' published cluster frequencies."""
from pathlib import Path
import pandas as pd,numpy as np,itertools
R=Path(__file__).resolve().parent;I=R/'inputs';O=R/'results';O.mkdir(exist_ok=True)
read=lambda name:pd.read_csv(I/f'{name}.csv')
a,b,c=map(read,['nucleus_ceiling','nucleus_second','nucleus_published'])
assert (a[['gsm','columns','max_keep_10','umi']]==b[['gsm','columns','max_keep_10','umi']]).all().all()
assert a.max_keep_10.sum()==27033 and a['columns'].sum()==36007
a['label']=c['snRNAseq sample'];a['reported']=c['Number of nuclei'];a['cap_minus_report']=a.max_keep_10-a.reported
a['pct_excluded']=a.excluded_10/a['columns']*100;a['max_after_min2']=b.max_keep_min2
a.to_csv(O/'qc_audit.csv',index=False)
n=int(a.reported.sum());assert n==27216
u=read('nucleus_proportions').set_index('BaselineProp.clusters')['BaselineProp.Freq']*n
assert max(abs(u-np.rint(u)))<.0001 and round(u.sum())==n
u=u.round().astype(int)
d=read('markers').query("gene=='Eda2r'").set_index('cluster')
def counts(s,p):
 return [i for i in range(s+1) if abs(i/s-p)<.00050000001]
def options(k):
 s=int(u[k])
 return [(i,i+j) for i,j in itertools.product(counts(s,d.loc[k,'pct.1']),counts(n-s,d.loc[k,'pct.2']))]
out=[[i,j,p,p-i-j,(p-i-j)/p] for (i,p),(j,q) in itertools.product(options('113Q-myo'),options('MTJ')) if p==q]
assert out
res=pd.DataFrame(out,columns=['n113Q_pos','nMTJ_pos','pooled_pos','other_pos','fraction_other'])
res.to_csv(O/'marker_rounding.csv',index=False)
print('published marker bounds',res.agg(['min','max']).to_string(index=False))
x=read('nucleus_sums')
m=x[(x.gene=='Eda2r')&(x['set']=='as_deposited')].set_index('gsm')
assert np.array_equal(m.loc[a.gsm,'count'],a.eda2r_umi) and np.array_equal(m.loc[a.gsm,'n_positive'],a.eda2r_detected)
out=[]
for (s,g),f in x.groupby(['set','gene']):
 mut=f[f.genotype=='AR113Q'];wt=f[f.genotype=='WT']
 assert len(mut)==len(wt)==3
 for col in ['cpm','detection']:
  h=mut[col];l=wt[col]
  fold=2**(np.log2(h).mean()-np.log2(l).mean()) if min(min(h),min(l))>0 else np.nan
  out.append([s,g,col,wt.n.sum(),mut.n.sum(),min(l),max(l),min(h),max(h),fold,sum(i>j for i in h for j in l)])
z=pd.DataFrame(out,columns='set gene measure nwt nmut wt_min wt_max mut_min mut_max fold higher_of9'.split())
print(z.query("gene=='Eda2r'").round(3).to_string(index=False))
z.to_csv(O/'nucleus_sensitivity.csv',index=False,float_format='%.11g')
