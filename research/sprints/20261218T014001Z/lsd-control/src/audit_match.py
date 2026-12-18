"""Independent checks of mouse RNA identity. Uses only current public MLVQ metadata and summary counts."""
import numpy as np,pandas as pd,sys
from pathlib import Path
from scipy.optimize import linear_sum_assignment
from scipy.stats import rankdata
def profile(path):
 p=pd.read_csv(path,sep='\t',dtype={'gene':str},na_filter=False)
 assert p.columns.tolist()[2:]==[str(i) for i in range(8)]
 assert (p.iloc[:,2:].sum()==900000).all()
 c=p[(p.gene_id!='unknown')&(p.gene_id!='conflict')]
 c=c[~c.gene.duplicated(keep=False)]
 c=c.set_index('gene').iloc[:,1:];c.columns=list(range(45,53))
 return c
def deposited():
 c=pd.read_csv('GSE230546_S22186_read_counts.txt.gz',index_col=0,sep='\t',na_filter=False)
 assert c.columns.tolist()==['MLVQ%d (raw)'%i for i in range(45,51)]
 c=c[~c.index.duplicated(keep=False)];c.columns=list(range(45,51))
 return c
def center(M):return M-M.mean(1,keepdims=True)
def test(block,x,y,panels,match):
 common=x.index.intersection(y.index)
 # Use pooled coverage without labels. Remove the disputed target.
 common=common[(x.loc[common].mean(1)>=5)&(y.loc[common].mean(1)>=50)&(common!='Kdm1a')]
 for fname,inds in [('all',common),('even',common[::2]),('odd',common[1::2])]:
  def trans(x):
   return center(np.log2((x.loc[inds].values+.5)/x.sum().values*1e6))
  X,Y=trans(x),trans(y)
  for label,a,b in [('all',X,Y),('within',np.c_[center(X[:,:3]),center(X[:,3:6]),center(X[:,6:])],np.c_[center(Y[:,:3]),center(Y[:,3:])])]:
   for mode in ['pearson','spearman']:
    if mode=='spearman':
     a,b=rankdata(a,axis=0),rankdata(b,axis=0)
    R=np.corrcoef(a.T,b.T)[:8,8:]
    row,col=linear_sum_assignment(-R)
    found=dict(zip(col,row))
    # Six candidates within the first six, unrestricted over all eight.
    scores=[]
    for j in range(6):
     s=R[:,j];order=np.argsort(-s);i=order[0]
     scores.append(dict(block=block,features=fname,genes=len(inds),centering=label,measure=mode,
       count_table_MLVQ=j+45,top_raw_MLVQ=i+45,joint_raw_MLVQ=found[j]+45,
       top_value=s[i],runner_up=s[order[1]],margin=s[i]-s[order[1]],**{'r_'+str(k+45):p for k,p in enumerate(s)}))
    match.extend(scores)
    panels.append(dict(block=block,features=fname,genes=len(inds),centering=label,measure=mode,
        individual_exact=sum(q['count_table_MLVQ']==q['top_raw_MLVQ'] for q in scores),
        joint_exact=sum(q['count_table_MLVQ']==q['joint_raw_MLVQ'] for q in scores),
        smallest_r=min(q['top_value'] for q in scores),
        minimum_advantage=min(q['margin'] for q in scores)))
def main(out,blocks):
 out.mkdir(parents=True,exist_ok=True)
 match=[];panels=[];marker=[]
 y=deposited()
 mats={f'block{i+1}':profile(f'block{i+1}.tsv') for i in range(blocks)}
 if blocks==2:mats['both']=sum(mats.values())
 for key,x in mats.items():
  test(key,x,y,panels,match)
  marker.append(dict(dataset=key,**{str(k):v for k,v in x.loc['Kdm1a'].items()}))
 marker.append(dict(dataset='processed',**{str(k):v for k,v in y.loc['Kdm1a'].items()}))
 for k,a in [('identity',match),('panels',panels),('target',marker)]:
  pd.DataFrame(a).to_csv(out/(k+'.csv'),index=False,float_format='%.9g')
 print(pd.DataFrame(marker).to_string(index=False));print(pd.DataFrame(panels).query("features=='all'").to_string(index=False))
if __name__=='__main__':main(Path(sys.argv[1]),int(sys.argv[2]) if len(sys.argv)>2 else 2)
