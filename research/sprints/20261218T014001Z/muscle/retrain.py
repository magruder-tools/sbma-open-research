"""M02 extension. Perturb training mice, reapply the original panel selection, track predictions."""
from pathlib import Path
import sys,itertools,hashlib
import numpy as np,pandas as pd
from train import load_training,cpm,unique,contrast,ot
from matrices import load
from score import pairs
NBOOT=1000
SEED=20261218
SIZES=[10,25,50]
TAGS=dict(ar52=[('ASO','AR113Q'),('AR113Q','WT')],orx=[('WT_ORX','WT_SHAM')],
 dht=[('WT_DHT','WT_Empty')],indarko=[('cARKO_DHT','Control_DHT')],
 dn21ta=[('DEN','sham')],dn21edl=[('DEN','sham')])
def prepare(folder):
 # Reconstruct the original candidate pool and paired differences. Sort symbols for tie breaking.
 m,ar,sm,d=load_training(folder)
 d=d[sorted(k for k in d if int(k.split('-')[1]) in (14,30,90))]
 a=cpm(ar);n=cpm(d)
 ok=m.chrom.isin(['chr'+str(i) for i in range(1,20)]) & m.type.eq('protein_coding') & unique(m.symbol)
 ok &= unique(sm).reindex(m.index,fill_value=False) & (sm.reindex(m.index)==m.symbol)
 ok &= (a.median(axis=1).reindex(m.index)>=1)&(n.median(axis=1).reindex(m.index)>=1)
 ok &= ~m.symbol.str.match(r'^(?:Rpl\d|Rps\d|Chrn|Eda2r$|Tnfrsf12a$|Eda$)')
 kept=m.symbol[ok].sort_values()
 assert len(kept)==10688
 a=a.loc[kept.index].set_axis(kept.values)
 av=np.log2(a+.5)
 n=np.log2(n.loc[kept.index]+.5)
 x=av.filter(regex='^ARKO_').values;y=av.filter(regex='^WT_').values
 d=np.hstack([n[[f'DN-{day}-{j}' for j in range(1,5)]].values-n[[f'CTL-{day}-{j}' for j in range(1,5)]].values for day in [14,30,90]])
 assert x.shape==y.shape==(10688,4) and d.shape==(10688,12)
 return a,x,y,d
def select(x,y,d,block):
 a,ase,al=contrast(x,y);n,nse,nl=contrast(d)
 na=np.ones(len(n),dtype=bool)
 for k in range(3):na &= d[:,k*block:(k+1)*block].mean(axis=1)*n>0
 good={'A':(np.abs(n)<=.25)&(al>0),'N':(np.abs(a)<=.25)&(nl>0)&na}
 groups=[]
 for tag,delta,margin,error in [('A',a,al,ase),('N',n,nl,nse)]:
  stat=margin/np.sqrt(error**2+.01)
  for sign in [1,-1]:
   allowed=np.flatnonzero(good[tag]&(sign*delta>0))
   groups.append(allowed[np.argsort(-stat[allowed],kind='stable')[:max(SIZES)]])
 assert all(len(k)==max(SIZES) for k in groups)
 return np.stack(groups).astype(np.int32)
def fixtures(folder,symbols):
 rows={}
 for s in load(folder,list(TAGS)):
  q=s.log().reindex(symbols)
  for hi,lo in TAGS[s.name]:
   key=s.name if s.name!='ar52' else ('ASO' if hi=='ASO' else 'disease')
   a=q.loc[:,s.group==hi].to_numpy().T;b=q.loc[:,s.group==lo].to_numpy().T
   rows[key]=a.mean(axis=0)-b.mean(axis=0)
   if key=='ASO':test_mice=np.stack([a,b])
 return pd.DataFrame(rows,index=symbols),test_mice
def draws(x,y,d):
 u=np.arange(4);w=np.arange(12)
 alpha=lambda drop:np.delete(u,drop)
 beta=lambda drop:np.delete(w,drop)
 init=select(x,y,d,4)
 yield 'original',init
 for j in range(4):
  yield 'omit_one_AR_mouse',select(x[:,alpha(j)],y,d,4)
  yield 'omit_one_AR_mouse',select(x,y[:,alpha(j)],d,4)
 for j in range(12):yield 'omit_one_DN_pair',select(x,y,d[:,beta(j)],4)
 for wt,ko,i,j,k in itertools.product(range(4),repeat=5):
  yield 'omit_one_per_stratum',select(x[:,alpha(ko)],y[:,alpha(wt)],d[:,beta([i,j+4,k+8])],3)
 rng=np.random.default_rng(SEED)
 for _ in range(NBOOT):
  xx=x[:,rng.integers(0,4,4)];yy=y[:,rng.integers(0,4,4)]
  ii=(rng.integers(0,4,(3,4))+np.array([[0],[4],[8]])).ravel()
  yield 'bootstrap',select(xx,yy,d[:,ii],4)
def apply_arrays(panel,test,k):
 values=test[panel[:,:,:k]]
 coverage=np.isfinite(values).sum(axis=2)
 effects=np.nansum(values,axis=2)/np.maximum(coverage,1)
 effects[coverage<.8*k]=np.nan
 return effects[:,0]-effects[:,1],effects[:,2]-effects[:,3]
def summarize(df,kind,k,name):
 a=df.to_numpy();a=a[np.isfinite(a)]
 row=dict(retrain=kind,per_sign=k,comparison=name,attempted=len(df),mapped=len(a))
 if len(a):row.update(min=a.min(),p025=np.quantile(a,.025),median=np.median(a),p975=np.quantile(a,.975),
                max=a.max(),fraction_positive=(a>0).mean(),fraction_negative=(a<0).mean())
 return row
def main(folder,dest,old):
 a,x,y,d=prepare(folder)
 holder={}
 for name,q in draws(x,y,d):holder.setdefault(name,[]).append(q)
 for key,v in holder.items():holder[key]=np.stack(v)
 orig=holder['original'][0]
 for identities,(axis,sign) in zip(orig,itertools.product(['A','N'],[1,-1])):
  r=old[old.axis.eq(axis)&old.sign.eq(sign)].sort_values('rank')
  assert a.index[identities].tolist()==r.symbol.tolist()
 print('Matched original 200 features and ranks',flush=True)
 test,units=fixtures(folder,a.index)
 rows=[];calibration=[];reused=[]
 for family,panels in holder.items():
  for k in SIZES:
   aa,nn=apply_arrays(panels,test.to_numpy(),k)
   at,nt=[pd.DataFrame(z,columns=test.columns) for z in [aa,nn]]
   if family=='original' and k==25:
    assert np.isclose(at.ASO.iloc[0],.11554174) and np.isclose(nt.ASO.iloc[0],-.3545,atol=.001)
   for tag,q in [('A',at),('N',nt)]:
    for col in q:rows.append(summarize(q[col],family,k,tag+'_'+col))
   rows.append(summarize(at.ASO-nt.ASO,family,k,'A_minus_N_ASO'))
   ac=at.indarko.gt(0)&at.orx.gt(0)&at.dht.lt(0)
   av=at[['indarko','orx','dht']].notna().all(axis=1)
   nc=nt.dn21ta.gt(0)&nt.dn21edl.gt(0)
   nv=nt[['dn21ta','dn21edl']].notna().all(axis=1)
   smaller=at.dn21ta.abs().lt(nt.dn21ta)&at.dn21edl.abs().lt(nt.dn21edl)
   cc=ac&nc&smaller;full=av&nv&at[['dn21ta','dn21edl']].notna().all(axis=1)
   valid=(at.ASO.notna()&nt.ASO.notna())
   for tag,mask in [('all',valid),('A_calibrates',valid&av&ac),('N_calibrates',valid&nv&nc),
                  ('both_and_weaker_A_in_DN',valid&full&cc)]:
    idx=at.ASO[mask];idy=nt.ASO[mask]
    calibration.append(dict(retrain=family,per_sign=k,condition=tag,n_draws=len(panels),A_covered=av.sum(),N_covered=nv.sum(),
      both_covered=full.sum(),included=len(idx),A_above_zero=(idx>0).sum(),N_below_zero=(idy<0).sum(),
      both_expected=((idx>0)&(idy<0)).sum(),A_median=idx.median(),N_median=idy.median()))
   for j,axis in enumerate(['A','N']):
    matches=(np.isin(panels[:,2*j,:k],orig[2*j,:k]).sum(axis=1)+
             np.isin(panels[:,2*j+1,:k],orig[2*j+1,:k]).sum(axis=1))
    reused.append(dict(retrain=family,per_sign=k,axis=axis,original_n=2*k,min_shared=matches.min(),
       median_shared=np.median(matches),mean_shared=np.mean(matches),max_shared=matches.max()))
   if family=='bootstrap':
    rng=np.random.default_rng(SEED+1)
    # Draw independently within the two four-library groups. Do not change the training set.
    choices=rng.integers(0,4,(len(panels),2,4))
    score=[]
    for j,tag in enumerate(['A','N']):
     unitscores=[]
     for z in units:
      aa,nn=apply_arrays(panels,z.T,k)
      unitscores.append([aa,nn][j])
     val=np.stack(unitscores,axis=1)
     means=np.take_along_axis(val,choices,axis=2).mean(axis=2)
     score.append(pd.Series(means[:,0]-means[:,1]))
     rows.append(summarize(score[-1],'bootstrap_and_test',k,tag+'_ASO'))
    rows.append(summarize(score[0]-score[1],'bootstrap_and_test',k,'A_minus_N_ASO'))
 ot(dest/'retraining.csv',pd.DataFrame(rows));ot(dest/'recalibration.csv',pd.DataFrame(calibration))
 ot(dest/'reselection.csv',pd.DataFrame(reused))
if __name__=='__main__':
 s=Path(sys.argv[2]);main(Path(sys.argv[1]),s,pd.read_csv(s/'features.csv'))
