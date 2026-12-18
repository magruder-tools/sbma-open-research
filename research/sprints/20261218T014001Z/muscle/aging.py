"""Human tissue age checks. Only aggregate summaries are emitted."""
from pathlib import Path
import re,sys,numpy as np,pandas as pd
from matrices import samples
from train import ot
from score import shift,holm
from acquire import get
from scipy import stats as ss
from biopsy import LABELS
EXTRA='SLC6A8 B2M GAPDH MYH3 MYH8 CHRNG CHRNE'.split()
def resource(k,folder):
 return get(f'ages{k}',folder)
def sample_info(k,folder):
 rec=[]
 for t,d,s in samples(folder,k):
  c={key:v for key,v in re.findall(r'!Sample_characteristics_ch1 = (.*?): (.+)',s)}
  if k==167186 and 'Bulk RNA-seq' not in d:continue
  sex=c.get('gender',c.get('Sex','unconfirmed'))[0].upper();age=float(c['age'])
  if k==144304:
   key=t.split('_')[0];g=c['group']
   assert t.split('_')[1]==c['gender'] and t.split('_')[-1]==g
  elif k==164471:
   key=t+'_COUNT';g='older' if age>=60 else 'younger' if age<40 else 'mid'
  elif k==242202:
   key=t;g=t.split('_')[0]
   assert (g=='YH')==(c['healthy/patient']=='healthy')
  elif k==167186:
   key=t;g=c['group']
   assert key==d[0] and t.startswith('X_')
  rec.append((key,age,sex,g))
 df=pd.DataFrame(rec,columns=['key','age','sex','group']).set_index('key')
 assert df.index.is_unique
 return df
def counts(k,folder,mp):
 sep=',' if k in [164471,167186] else '\t'
 x=pd.read_csv(resource(k,folder),sep=sep,index_col=0)
 d=sample_info(k,folder)
 if k==164471:x=x[[c for c in x if c.endswith('_COUNT')]]
 elif k==144304:
  x=x.loc[x.index.str.startswith('ENSG')].copy()
  x.index=x.index.str.replace(r'\.\d+(?=_|$)','',regex=True)
  for name in x.columns:
   key,sex,g=name.split('_',2)
   assert d.loc[key,'sex']==sex and d.loc[key,'group'].startswith(g[:2])
  x.columns=x.columns.str.split('_').str[0]
 elif k==242202:x=x.drop(columns=['gene_name','gene_biotype'])
 assert set(d.index)==set(x.columns)
 assert x.index.is_unique and (x>=0).all().all() and x.columns.is_unique
 d=d.loc[x.columns]
 assert not d.isna().any().any()
 if k==167186:
  d=d[d.group!='UNCLASSIFIED']
  assert len(d)==72
  x=x[d.index]
 x=x.astype(float)
 positive=np.log(x[(x>0).all(axis=1)])
 sf=np.exp(positive.sub(positive.mean(axis=1),axis=0).median())
 ids=[g if k==167186 else mp[g] for g in LABELS+EXTRA]
 want=x.reindex(ids);want.index=LABELS+EXTRA
 cpm=want/x.sum()*1e6;normalized=want/sf
 qc={'gse':k,'n_libraries':len(x.columns),'genes':len(x),'all_positive_genes':len(positive),
     'median_library':np.median(x.sum()),'median_detected':np.median((x>0).sum(axis=0))}
 return d,want,normalized,cpm,qc
def compare(k,m,d,raw,norm,cp,first,second,sex):
 mask1=(d.group==first)&(d.sex==sex);mask2=(d.group==second)&(d.sex==sex)
 x=norm.loc[m,mask1].to_numpy();y=norm.loc[m,mask2].to_numpy()
 assert min(len(x),len(y))>=5
 gap=d.age[mask1].mean()-d.age[mask2].mean()
 info=dict(gse=k,group=first,reference=second,sex=sex,metric=m,n1=len(x),n2=len(y),age_difference=gap)
 if np.isnan(x).any() or np.isnan(y).any():return dict(**info,status='unmapped')
 a,b=np.log2(x+.5),np.log2(y+.5)
 ref=shift(a,b)
 add=(raw.loc[m,mask1].eq(0).sum(),raw.loc[m,mask2].eq(0).sum())
 def diff(z1,z2,pc):return np.log2(z1+pc).mean()-np.log2(z2+pc).mean()
 r=ss.ttest_ind(a,b,equal_var=False) if np.std(a)>0 or np.std(b)>0 else None
 return dict(**info,status='ok',**ref,welch_p=r.pvalue if r else None,zero_num=add[0],zero_ref=add[1],
    pooled_median_count=np.median(raw.loc[m,mask1|mask2]),
    normalized_ratio_of_means=np.log2((x.mean()+.5)/(y.mean()+.5)),
    cpm_delta=diff(cp.loc[m,mask1].values,cp.loc[m,mask2].values,.5),
    pc01=diff(x,y,.1),pc2=diff(x,y,2.0),
    scaled_17p5y=17.5*ref['delta']/gap if abs(gap)>15 else None,
    scale_low=17.5*ref['welch_low']/gap if gap>15 else None,
    scale_high=17.5*ref['welch_high']/gap if gap>15 else None)
def slope(d,norm):
 a=d.loc[d.sex=='M','age'].to_numpy();y=np.log2(norm.loc['TNNT2',d.sex=='M'].to_numpy()+.5)
 assert len(a)==33
 z=a-a.mean();b=(z@y)/(z@z);err=y-y.mean()-b*z
 h=1/len(a)+z**2/(z@z)
 se=np.linalg.norm(z*err/(1-h))/(z@z)
 width=ss.t.ppf(.975,len(a)-2)*se
 return dict(gse=164471,metric='TNNT2',n_male=len(a),per17p5=17.5*b,low=17.5*(b-width),high=17.5*(b+width),rank_correlation=ss.spearmanr(a,y).statistic)
def discrepancies(d,r,n,c):
 alt=d.copy()
 alt['age']=[int(v.split('_')[1][3:]) for v in alt.index]
 alt['sex']=[v.split('_')[2] for v in alt.index]
 alt['group']=np.select([alt.age<40,alt.age>=60],['younger','older'],'mid')
 ok=d.eq(alt).all(axis=1)
 assert (d.sex!=alt.sex).sum()==2 and (d.age!=alt.age).sum()==3
 yield from (
    dict(policy=name,n_used=len(info),**compare(164471,'TNNT2',info,r[info.index],n[info.index],c[info.index],'older','younger','M'))
    for name,info in [('characteristic',d),('title',alt),('agree',d[ok])])
def main(folder,dest):
 names=pd.read_csv(resource(164471,folder),usecols=['Tracking_ID','HG19en82 Gene Name']).dropna()
 names=names[names['HG19en82 Gene Name'].isin(LABELS+EXTRA)]
 assert len(names)==len(LABELS+EXTRA) and names['HG19en82 Gene Name'].is_unique
 mp=names.set_index('HG19en82 Gene Name').Tracking_ID.to_dict()
 assert mp['TNNT2']=='ENSG00000118194'
 contrasts={164471:[('older','younger','M')],144304:[('Fit','Young','M'),('Frail','Fit','M')],
            167186:[('Old Healthy','Young Healthy','U'),('Sarcopenia','Old Healthy','U')],
            242202:[('OP','YP','M')]}
 out=[];qc=[]
 for k,comps in contrasts.items():
  d,r,n,c,q=counts(k,folder,mp);qc.append(q)
  for first,second,sex in comps:
   for m in LABELS+EXTRA:out.append(compare(k,m,d,r,n,c,first,second,sex))
  if k==164471:
   ot(dest/'age_slope.csv',pd.DataFrame([slope(d,n)]))
   ot(dest/'age_fields.csv',pd.DataFrame(list(discrepancies(d,r,n,c))))
 p=pd.DataFrame(out)
 primary=p.metric.eq('TNNT2')&p.group.isin(['older','Fit','Old Healthy'])
 assert primary.sum()==3 and p.loc[primary,'welch_p'].notna().all()
 p.loc[primary,'holm3']=holm(p.loc[primary,'welch_p'])
 ot(dest/'age_contrasts.csv',p);ot(dest/'age_qc.csv',pd.DataFrame(qc))
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))
