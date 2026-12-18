"""M08b. Fixed comparison on additional development, muscle, organ and tumor references."""
from pathlib import Path
import sys,re
import numpy as np,pandas as pd
from train import ot,mapping,unique,cpm
from matrices import samples
from acquire import get
from profile_inputs import source
from profile_similarity import make,mask,distance,KEY,ALT
from profile_fit import optimize,parts,dist

def load_extra(folder,genes):
 m=mapping(folder)
 scores={};info=[]
 def read(n,j=1,**kw):
  return pd.read_csv(get('id'+str(n)+'_'+str(j),folder),**{'index_col':0,'sep':'\t',**kw})
 def clean(s):return ' '.join(s.split())
 def rec(n):
  key='id'+str(n)
  x=pd.read_csv(get(key,folder),sep='\t',comment='#',index_col=0)
  md=pd.read_csv(get(key+'md',folder),sep='\t').set_index('external_id')
  assert set(md.index)==set(x) and set(md.library_strategy)=={'RNA-Seq'}
  assert set(x.index)==set(m.original)
  labels={s.splitlines()[0]:clean(t) for t,d,s in samples(folder,n)
          if 'organism_ch1 = Mus musculus' in s and 'library_strategy = RNA-Seq' in s}
  assert set(labels)==set(md.sample_name) and len(labels)==len(set(labels.values()))
  assert all(clean(s.sample_title)==labels[s.sample_name] for s in md.itertuples())
  return x.T.groupby(md.sample_name).sum().T.rename(columns=labels)
 def add(n,label,kind,x,pattern,k):
  a=x.filter(regex=pattern).copy()
  assert a.shape[1]==k,(label,list(a))
  if a.index.str.startswith('ENSMUSG',na=False).mean()>.5:
   a.index=m.symbol.reindex(a.index.str.split('.').str[0]).values
  a=a[unique(a.index)&a.index.isin(genes)]
  assert np.isfinite(a.to_numpy()).all() and (a>=0).all().all()
  z=cpm(a).median(axis=1)
  key=f'{n}_{label}'
  assert key not in scores
  scores[key]=z*1e6/z.sum()
  info.append(dict(label=key,study=n,family=kind,n_profiles=k,n_mapped=len(z)))
 # Whole-organ data. Match archive matrix and metadata by full library identifier.
 a=read(325051,sep=',');b=read(325051,2,sep=',')
 assert len(b)==160 and b['USED'].eq('T').all() and set(b.index)==set(a)
 assert b.index.is_unique and b['name'].is_unique and a.columns.is_unique
 d={t:(s,ds[0].split(': ')[1]) for t,ds,s in samples(folder,325051)}
 for row in b.itertuples():
  full,alias=d[row.name]
  assert alias+'_' in row.Index and 'tissue: '+row.organ in full and 'batch: '+row.sex in full
 b=b.loc[a.columns]
 assert np.array_equal(a.sum(),b.nCount_RNA) and np.array_equal((a>0).sum(),b.nFeature_RNA)
 assert b.loc[b.organ.eq('Ovary'),'sex'].eq('male').sum()==5
 for (organ,batch),sub in b.groupby(['organ','sex']):
  label=organ.replace(' ','_')+('_'+batch if organ not in ['Testis','Ovary'] else '')
  family={'Muscle':'organ_muscle','Ovary':'gonad','Testis':'gonad'}.get(organ,'other_organ')
  add(325051,label,family,a[sub.index],'.',5)
 # Check sex markers separately on the original matrix, before autosome restriction.
 assert a.index.is_unique
 lib=cpm(a)
 y=lib.loc['Ddx3y Eif2s3y Kdm5d Uty'.split()].sum()
 assert 'Xist' not in lib.index
 metrics=pd.DataFrame({'Y_sum':y,'Foxl2':lib.loc['Foxl2'],'Prm1':lib.loc['Prm1']})
 sex=[]
 for g in ['Ovary','Testis','other_male','other_female']:
  ix=b.organ.eq(g) if not g.startswith('other') else (~b.organ.isin(['Ovary','Testis']))&b.sex.eq(g.split('_')[1])
  for key in metrics:
   z=metrics.loc[ix,key]
   sex.append(dict(group=g,marker=key,n_profiles=len(z),median_cpm=z.median(),min_cpm=z.min(),max_cpm=z.max()))
 # Fetal gonads and mixed adult somatic inputs. The pooled plus-testis library is separate.
 x=rec(119411)
 for age in [11,12,14,16,18,20]:
  add(119411,f'fetal_ovary_{age}_5','gonad',x,f'_{age}_5$',2 if age==11 else 1)
 add(119411,'somatic','pooled',x,'^Tissues$',1)
 add(119411,'somatic_with_testis','pooled',x,'^TissuesTestis$',1)
 x=rec(130229)
 add(130229,'spermatogonia_WT','germ_cell',x,'^WT_Kitmoins_',2)
 add(130229,'oocytes_het','germ_cell',x,'^WT_oocytes_',2)
 add(130229,'MII_het','germ_cell',x,'_MII_WT$',9)
 x=rec(105003)
 for k,row in [('DR_ESC','RNA-DR-'),('Oct4_ESC','RNA-Oct4-GFP-ESC'),('Oct4_H_ESC','RNA-Oct4-GFP-H-ESC'),('NPC','RNA-NPC')]:
  add(105003,k,'neural_progenitor' if k=='NPC' else 'ESC',x,row,1)
 x=rec(118582)
 for k,row in [('CDGC1','^CDGC1'),('CDGC6','^CDGC6'),('ESC','^control ESC')]:
  add(118582,k,'pluripotent',x,row,2)
 x=read(182508)
 assert set(x)==set(t for t,d,s in samples(folder,182508))
 for k,row in [('teratoma_fresh','TF'),('teratoma_expanded','TE'),('satellite_fresh','SF'),('satellite_expanded','SE')]:
  add(182508,k,'myogenic',x,'^'+row,2)
 x=read(140247).iloc[:,5:]
 assert set(x)==set(t.split(': ')[1] for t,d,s in samples(folder,140247))
 for p in ['Medulla_neg','Medulla_gfp','Cortex_neg','Cortex_gfp']:
  add(140247,p,'adrenal',x,'^'+p,2 if p=='Medulla_neg' else 3)
 x=read(230264)
 assert sum('RUNX1T1 WT' in t for t,d,s in samples(folder,230264))==11
 add(230264,'ganglia_WT','ganglia',x,'MYCNneg_RUNX1t1Hom_Wk2_CG',4)
 add(230264,'ganglia_MYCN','ganglia',x,'MYCNpos_RUNX1t1Hom_Wk2_CG',3)
 add(230264,'tumor_MYCN','neuroblastoma',x,'MYCNpos_RUNX1t1Hom_Tumour',4)
 x=rec(69869);add(69869,'tumor_MYCN','neuroblastoma',x,'-Control$',4)
 x=rec(124051)
 add(124051,'tumor_MYCN','neuroblastoma',x,'^Th-MycN ',4)
 add(124051,'lymphoma_Myc','lymphoma',x,'^EμMyc ',4)
 return pd.DataFrame(info).set_index('label'),pd.DataFrame(scores),pd.DataFrame(sex)

def compare(ref,test,site,labels):
 d=distance(ref,test,site.index)
 base=d.min(axis=1).to_frame('nearest_distance')
 base['nearest']=d.idxmin(axis=1)
 base['family_of_nearest']=base.nearest.map(labels)
 base['genes']=len(site)
 base['n_ref']=ref.shape[1]
 b=parts(test.loc[site.index],site)
 for skip in ['none',KEY,ALT]:
  eligible=labels.reindex(ref.columns).ne(skip)
  a=parts(ref.loc[site.index,eligible],site)
  scores=[];gaps=np.zeros(test.shape[1])
  for j in range(2):
   rows=[]
   for k,col in enumerate(test.columns):
    w,cost,gap=optimize(a[j],b[j][:,k])
    rows.append(dist(b[1-j][:,k],a[1-j]@w))
    gaps[k]=max(gaps[k],gap)
   scores.append(rows)
  base['error_'+skip]=np.mean(scores,axis=0)
  base['max_gap_'+skip]=gaps
  if skip!='none':base[skip+'_gain']=1-base.error_none/base['error_'+skip]
 base.index.name='label'
 return base

def main(folder,inputs,dest):
 info,_,r,q,chrom=inputs
 extra,x,sex=load_extra(folder,r.index)
 panel=mask(r)[25]
 extra['panel_coverage']=x.loc[panel].notna().sum()
 extra['broad']=extra.panel_coverage>=.85*len(panel)
 # Keep the original 20-gene inequality and its original scale.
 model=pd.read_csv(Path(__file__).resolve().parent/'results/profile_model.csv').iloc[:20].set_index('symbol')
 upper=r.loc[model.index,info.loc[r.columns].family.ne(KEY)].max(axis=1)
 assert np.allclose(upper,model.max_alternative,rtol=1e-7)
 indiv=(x.loc[model.index]+.5).div(upper+.5,axis=0)
 extra['markers_present']=indiv.notna().sum()
 extra['mean_ratio']=indiv.mean(skipna=False)
 extra['median_ratio']=indiv.median(skipna=False)
 extra['n_above']=(indiv>1).sum()
 extra['Asz1_ratio']=indiv.loc['Asz1'];extra['Cox7b2_ratio']=indiv.loc['Cox7b2']
 assert len(extra)==64 and extra.n_profiles.sum()==234 and (extra.n_mapped==len(r)).all()
 assert extra.markers_present.eq(20).all() and extra.broad.all()
 added=x.loc[:,extra.broad]
 genes=panel[added.loc[panel].notna().all(axis=1)]
 labels=info.loc[r.columns,'family']
 new=compare(r,added,chrom.loc[genes],labels)
 alt=pd.concat([r,added],axis=1)
 links=pd.concat([labels,extra.family.replace({'organ_muscle':ALT})])
 out=compare(alt,q,chrom.loc[genes],links)
 ot(dest/'external_medians.csv',extra.join(new).reset_index())
 ot(dest/'external_queries.csv',out.reset_index())
 ot(dest/'external_batch.csv',sex)
if __name__=='__main__':main(Path(sys.argv[1]),make(source(Path(sys.argv[1]))),Path(sys.argv[2]))
