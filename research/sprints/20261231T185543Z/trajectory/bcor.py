"""Does a reported expression program in iPSCs align with differences in SBMA cultures?
All projections are descriptive and use independent public, aggregate reference effects.
"""
from collections import defaultdict
from pathlib import Path
import sys,itertools
import numpy as np
import pandas as pd
from openpyxl import load_workbook
from scipy.stats import spearmanr
from source import checked,save
from related import isogenic,PR,CONTEXT,versions,ratio_scale,common
from ncbi_compare import match,GENES
from counter import ncbi
from joint import data_versions,donor

REF='41588_2022_1147_MOESM4_ESM.xlsx'
EARLY='UTF1 VENTX IRX4 PITX2 MIXL1 FOXC1 RAX'.split()
LATE='PAX7 TBX1 PAX3 TUBB3 DCX FOXG1'.split()
DISCOVERY=['BCOR','FOXC1']
DROP='CRYZ TYW3 CNTN2 ENSG00000291079 ZNF736 LYNX1 CAT BCOR PNMA3 RPS4Y1 PDCD6P1 ENSG00000291065'.split()
SEEN=set(GENES+EARLY+LATE+DISCOVERY+DROP)
def table(source):
    w=load_workbook(checked(source,REF),read_only=True,data_only=True)
    # Only the differential-expression worksheet is used.
    t=list(w['Table_S13_DGE_INSIGNIA_BCOR'].values)
    w.close()
    q=pd.DataFrame(t[3:],columns=t[2]).set_index('GeneID')
    assert q.index.is_unique and len(q)==10486 and (q.padj<.05).all()
    assert q.index.str.fullmatch('ENSG[0-9]{11}').all()
    assert np.all(np.sign(q.log2FoldChange)==np.sign(q.stat))
    assert all(q.loc[q.Symbol==s,'stat'].iat[0]>0 for s in EARLY[:-1])
    assert q.loc[q.Symbol=='RAX','stat'].iat[0]<0
    q['unambiguous']=q.Symbol.notna()&~q.Symbol.duplicated(keep=False)
    return q
def select(t,each):
    up=t[t.stat>0].sort_values('stat',ascending=False,kind='stable')
    dn=t[t.stat<0].sort_values('stat',ascending=True,kind='stable')
    if each:
        up=up.iloc[:each];dn=dn.iloc[:each]
    assert min(len(up),len(dn))>=2
    return pd.concat([up,dn])
def signed(w):
    return (w>0)/(w>0).sum()-(w<0)/(w<0).sum()
def single(ef,w):
    m=ef[w>0];n=ef[w<0]
    return np.r_[(m.sum()-m)/(len(m)-1)-n.mean(),m.mean()-(n.sum()-n)/(len(n)-1)]
def analyze(mat,subjects,stats):
    # First subjects columns = corrected or comparison, then parental or SBMA.
    w=np.sign(stats)
    weights=signed(w)
    n=subjects
    observed=mat[:,:n].mean(1)-mat[:,n:].mean(1)
    val=weights @ mat
    a=val[:n];b=val[n:]
    diff=a[:,None]-b
    loo=single(observed,w)
    dropped=np.r_[(a.sum()-a)/(len(a)-1)-b.mean(),a.mean()-(b.sum()-b)/(len(b)-1)]
    scores=[]
    for k in itertools.combinations(range(len(val)),n):
        subset=val[list(k)].sum()
        scores.append(subset/n-(val.sum()-subset)/(len(val)-n))
    scores=np.asarray(scores)
    assert np.allclose(scores[0],diff.mean())
    return dict(higher_genes=(w>0).sum(),lower_genes=(w<0).sum(),up_mean=observed[w>0].mean(),
         down_mean=observed[w<0].mean(),signed_score=diff.mean(),ratio=2**diff.mean(),
         rho_stat=spearmanr(observed,stats).statistic,expected=(w*observed>0).sum(),
         opposite=(w*observed<0).sum(),min_pair=diff.min(),max_pair=diff.max(),
         positive_pairs=(diff>0).sum(),pairs=diff.size,min_drop_gene=loo.min(),max_drop_gene=loo.max(),
         min_drop_unit=dropped.min(),max_drop_unit=dropped.max(),
         equal_or_greater=(scores>=scores[0]-1.e-10).sum(),allocations=len(scores))
def map_reference(t,a):
    # Map by exact stable ID, then by unambiguous printed symbol. No arbitrary duplicate selection.
    h=a.index.get_indexer(t.index)
    g=np.where(t.unambiguous,a.index.get_indexer(t.Symbol),-1)
    use=np.where(h>=0,h,g)
    conflict=(h>=0)&(g>=0)&(h!=g)
    use[conflict]=-1
    dup=(use>=0)&pd.Index(use).duplicated(keep=False)
    use[dup]=-1
    return use,dict(reference=len(t),distinct_named=t.unambiguous.sum(),hit_stable=(h>=0).sum(),
          hit_label=(g>=0).sum(),dual=conflict.sum(),competing=dup.sum(),matched=(use>=0).sum())

def related(t,folder,extra,results):
    a,meta,_=isogenic(folder)
    b,k=ncbi(extra,'GSE248085',meta)
    idx,info=map_reference(t,a)
    ib,_=match(a,k)
    rr=np.flatnonzero(idx>=0)
    aa=idx[rr]
    bb=ib[aa]
    for label,raw,allok in [('deposited',a.to_numpy(),np.ones(len(rr),bool)),('ncbi',b.to_numpy(),bb>=0)]:
        ref=t.iloc[rr[allok]].copy()
        ref['row']=(aa if label=='deposited' else bb)[allok]
        med=np.asarray([np.median(raw[ref.row,start:start+4],1) for start in [0,4]])
        for j,group in enumerate(['SBMA','SCA1']):
            x=raw[:,4*j:4*j+4]
            z=next(versions(x))[1][:,[2,3,0,1]]
            tag=dict(comparison=group,counts=label)
            results['bcor_mapping'].append(dict(**tag,**info,both_or_source=len(ref),
                   median10=(med[j]>=10).sum(),median10_in_both=(med.min(0)>=10).sum()))
            for key,remove in [('omit_two',set(DISCOVERY)),('omit_seen',SEEN),('all',set())]:
                retained=~ref.Symbol.isin(remove)&~ref.index.isin(remove)
                for minimum in [0,10,50]:
                    for mode,quant in [('within',med[j]),('common',med.min(0))]:
                        if (minimum!=10 or key!='omit_two') and mode!='within':continue
                        u=ref[retained&(quant>=minimum)]
                        for each in [0,25,100,250]:
                            f=select(u,each)
                            res=analyze(z[f.row],2,f.stat.to_numpy())
                            results['bcor_scores'].append(dict(**tag,exclude=key,median_min=minimum,
                                 abundance=mode,per_side=each,genes=len(f),**res))
                            if key=='omit_two' and mode=='within' and each==100 and minimum==10 and label=='deposited':
                                q=z[f.row]
                                values=q[:,:2].mean(1)-q[:,2:].mean(1)
                                for row,stat,gene,ef in zip(f.index,np.sign(f.stat),f.Symbol,values):
                                    results['bcor_100'].append(dict(**tag,stable_id=row,symbol=gene,
                                         expected=int(stat),corrected_over_parental=2**ef))
            by_idx=a.index.get_indexer(['BCOR']+EARLY+LATE)
            if label=='ncbi':
                by_idx=np.where(by_idx>=0,ib[by_idx],-1)
            for i,(symbol,loc) in enumerate(zip(['BCOR']+EARLY+LATE,by_idx)):
                predicted=0 if not i else (1 if symbol in EARLY[:-1]+LATE[:3] else -1)
                if loc>=0:
                    y=z[loc]
                    value=y[:2].mean()-y[2:].mean()
                    pairs=y[:2,None]-y[None,2:]
                    det=x[loc]
                    add=dict(raw_parental=det[:2].mean(),raw_corrected=det[2:].mean(),
                         median_at_least_10=np.median(det)>=10,minimum_count=det.min(),ratio=2**value,
                         direction_match=value*predicted>0 if i else None,
                         pairs_match=(pairs*predicted>0).sum() if i else None)
                else:add={}
                results['bcor_examples'].append(dict(**tag,group='early' if symbol in EARLY else ('late' if symbol in LATE else 'index'),
                                           gene=symbol,expected=predicted,available=loc>=0,**add))

def cross(t,cache,results):
    _,d,a,b=next(data_versions(cache))
    mat=donor(a,b)
    common=t.index.intersection(d.index[d.main])
    for key,remove in [('omit_two',set(DISCOVERY)),('omit_seen',SEEN)]:
        u=t.loc[common]
        u=u[~u.Symbol.isin(remove)&~u.index.isin(remove)&~d.loc[u.index].key.isin(remove)]
        for each in [0,25,100,250]:
            f=select(u,each)
            idx=d.index.get_indexer(f.index)
            for name,z,n,arms in zip(['Ogura','Onodera'],mat,[3,4],[['DHT','vehicle'],['NT','P4']]):
                for arm,v in zip(arms+['mean'],[z[idx,0],z[idx,1],z[idx].mean(1)]):
                    # Controls before cases, to parallel corrected before parental.
                    comp=np.c_[v[:,n:],v[:,:n]]
                    r=analyze(comp,comp.shape[1]-n,f.stat.to_numpy())
                    results['bcor_other'].append(dict(cohort=name,arm=arm,exclude=key,
                                                per_side=each,genes=len(f),**r))
def run(source,folder,extra,cache,out):
    t=table(source)
    results=defaultdict(list)
    related(t,folder,extra,results)
    cross(t,cache,results)
    for key,r in results.items():save(out,key,r)
if __name__=='__main__':
    run(*sys.argv[1:])
