from audit_match import profile,deposited
from pathlib import Path
import pandas as pd,numpy as np,sys
def project(x,y,training,group,width,min_avg):
 # Filter on deposited coverage in training columns. The evaluated archive
 # block can only affect which gene names have a unique annotation.
 good=y[training].mean(axis=1)>=min_avg
 ids=y.index[good].intersection(x.index).difference(['Kdm1a'])
 z=np.log2((y.loc[ids,training]+.5)/y[training].sum()*1e6)
 fc=z.loc[:,z.columns>=48].mean(1)-z.loc[:,z.columns<=47].mean(1)
 fg=fc.nlargest(width).index
 bg=fc.nsmallest(width).index
 assert len(set(fg).intersection(bg))==0
 def pair(x):
  z=np.log2((x+.5)/x.sum()*1e6)
  return z.loc[fg].mean()-z.loc[bg].mean()
 scores=pair(x[group])
 gap=pair(x[training])
 base=gap[gap.index<=47].mean()
 high=gap[gap.index>=48].mean()
 return [dict(library=k,per_direction=width,coverage=min_avg,
    signed_log2=t,reference_45_47=base,reference_48_50=high,
    relative_to_training_centers=(t-base)/(high-base)) for k,t in scores.items()]
def main(out):
 y=deposited()
 a,b=profile('block1.tsv'),profile('block2.tsv')
 d=[]
 for name,x in [('both',a+b),('block1',a),('block2',b)]:
  for w in [200,50,500,1000]:
   for m in [100,500]:
    for i in range(45,52):
     train=[j for j in range(45,51) if j!=i]
     tar=[i] if i<51 else [51,52]
     for row in project(x,y,train,tar,w,m):
      d.append(dict(dataset=name,**row))
 df=pd.DataFrame(d)
 df.to_csv(out/'projection.csv',index=False,float_format='%.10g')
 print(df.iloc[:8].to_string(index=False));print(df.groupby('library')['relative_to_training_centers'].agg(['min','median','max']))
if __name__=='__main__':main(Path(sys.argv[1]))
