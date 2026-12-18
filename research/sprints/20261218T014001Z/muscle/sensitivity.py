"""Secondary stress tests after seeing primary effects. No claim of independent validation."""
import numpy as np,pandas as pd, sys,openpyxl as op
from pathlib import Path
from matrices import load
from train import ot
from score import results,pairs,measure
from acquire import get
def main(folder,dest):
 out=[];gout=[];segments=[];checks=[]
 fs=pd.read_csv(dest/'features.csv')
 for st in load(folder):
  lg=st.log('median');v=st.log();raw=st.raw()
  names=[x.upper() if st.name=='human' else x for x in ['Slc6a8','B2m','Gapdh']]
  if all(x in lg.index for x in names):
   s,b,h=names
   t=pd.DataFrame({'Slc6a8_B2m':np.log2((raw.loc[s]+.5)/(raw.loc[b]+.5)),
                   'Slc6a8_Gapdh':np.log2((raw.loc[s]+.5)/(raw.loc[h]+.5)),
                   'B2m_median':lg.loc[b],'Slc6a8_median':lg.loc[s],'Gapdh_median':lg.loc[h]})
   out+=list(results(st,t))
  if st.name=='ar52':
   for axis in ['A','N']:
    for cut in [10,25,50]:
     features=fs[(fs.axis==axis)&(fs['rank']<=cut)]
     assert set(features.symbol)<=set(v.index)
     for g in ['ASO','AR113Q']:
      ref='WT' if g=='AR113Q' else 'AR113Q'
      diff=v.loc[features.symbol,st.group==g].mean(axis=1)-v.loc[features.symbol,st.group==ref].mean(axis=1)
      positive=features[features.sign==1].symbol.tolist()
      negative=features[features.sign==-1].symbol.tolist()
      delta=diff.loc[positive].mean()-diff.loc[negative].mean()
      loo=[diff.loc[[z for z in positive if z!=drop]].mean()-diff.loc[[z for z in negative if z!=drop]].mean() for drop in features.symbol]
      orient=diff*features.set_index('symbol').sign
      gout.append(dict(axis=axis,top_n=cut,numerator=g,comparator=ref,delta=delta,
         loo_gene_min=min(loo),loo_gene_max=max(loo),positive_consistency_n=(orient>0).sum(),n_genes=len(features),
         median_up_minus_down=diff.loc[positive].median()-diff.loc[negative].median()))
  if st.name.startswith('bac'):
   sc,_=measure(st,fs)
   for k in ['A','N','Slc6a8','Slc6a8_median','gamma_epsilon','Chrng','Chrne']:
    x=sc[k]
    for region in ['e','p','p_minus_e']:
     if region=='p_minus_e':z=x.where(x.index.str.endswith('_p'),-x).groupby(st.unit).sum()
     else:z=x.loc[x.index.str.endswith('_'+region)].groupby(st.unit).mean()
     labels=st.group.groupby(st.unit).first()
     s0=z[labels=='SBMA'];r=z[labels=='rescue']
     change=s0.mean()-r.mean()
     segments.append(dict(study=st.name,region=region,metric=k,n_SBMA=len(s0),n_rescue=len(r),sbma_minus_rescue=change))
  if st.name=='indarko':
   sc,_=measure(st,fs);gr=st.group
   for k in ['A','N','A_top10','A_top50','N_top10','N_top50']:
    cells=['cARKO_DHT','cARKO_Sham','Control_DHT','Control_Sham']
    arms=[sc.loc[gr==arm,k].values for arm in cells]
    signs=np.array([1,-1,-1,1])
    d=sum(s*x.mean() for s,x in zip(signs,arms))
    loo=[d+s*((x.sum()-a)/(len(x)-1)-x.mean()) for x,s in zip(arms,signs) for a in x]
    checks.append(dict(metric=k,cARKO_DHT_effect_minus_control_DHT_effect=d,loo_low=min(loo),loo_high=max(loo)))
 ot(dest/'b2m.csv',pd.DataFrame(out));ot(dest/'gene_sensitivity.csv',pd.DataFrame(gout))
 ot(dest/'regions.csv',pd.DataFrame(segments));ot(dest/'DHT_interaction.csv',pd.DataFrame(checks))
 wb=op.load_workbook(get('kub',folder),read_only=True,data_only=True)
 oo=[]
 for sh in wb:
  it=sh.values;cols=next(it)
  for i,r in enumerate(it,2):
   if r[1]=='B2m':
    d=dict(zip(cols,r))
    oo.append(dict(sheet=sh.title,row=i,**{k:d[k] for k in ['gene','baseMean','log2FoldChange','lfcSE','pvalue','padj']}))
 ot(dest/'b2m_source.csv',pd.DataFrame(oo))
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))
