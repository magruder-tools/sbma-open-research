from pathlib import Path
import pandas as pd,numpy as np
R=Path(__file__).resolve().parent;I=R/'inputs';O=R/'results';O.mkdir(exist_ok=True)
d=pd.read_csv(I/'followup_design.csv');x=pd.read_csv(I/'followup_values.csv');m=pd.read_csv(I/'followup_map.csv')
assert len(d)==15 and len(x)==15*len(m) and not x.duplicated(['gsm','transcript']).any()
assert set(x.transcript)==set(m.transcript)
assert d.groupby(['months','genotype']).size().tolist()==[4,4,3,4]
z=x.groupby(['gsm','genotype','months','gene'])[['TPM','reads']].sum().reset_index().merge(d[['gsm','total_reads']],on='gsm',validate='many_to_one')
z['cpm']=z.reads/z.total_reads*1e6
z.to_csv(O/'followup_gene_sums.csv',index=False)
out=[]
for age in [1,2]:
 for scale in ['TPM','cpm']:
  table=z[z.months==age].pivot(index=['genotype','gsm'],columns='gene',values=scale)
  for gene in ['Tnfrsf12a','Eda']:table['Eda2r_over_'+gene]=table.Eda2r/table[gene]
  for col,t in table.items():
   if min(t)<=0 or not np.isfinite(t).all():continue
   l=np.log2(t);a=l.loc['AR100Q'];b=l.loc['WT']
   drop=[a.drop(i).mean()-b.mean() for i in a.index]+[a.mean()-b.drop(i).mean() for i in b.index]
   out.append([age,scale,col,len(a),len(b),2**a.mean(),2**b.mean(),2**(a.mean()-b.mean()),2**min(drop),2**max(drop),sum(i>j for i in a for j in b),len(a)*len(b)])
w=pd.DataFrame(out,columns='month scale gene n_mutant n_control mutant_gmean wt_gmean fold drop_min drop_max higher pairs'.split())
w.to_csv(O/'followup_fold.csv',index=False,float_format='%.10g')
print(w[w.gene.isin(['Eda2r','Eda','Tnfrsf12a','Eda2r_over_Tnfrsf12a','Eda2r_over_Eda','Tnfsf12'])].round(3).to_string(index=False))
