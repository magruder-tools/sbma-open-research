"""Cross-check measurements using NCBI's processing of the same public runs."""
from collections import defaultdict
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from scipy.optimize import linear_sum_assignment
from counter import ncbi
from related import isogenic,metadata,prior_checked,PR,CONTEXT,ratio_scale,versions,panels,common,common_map
from supplement import EXTRA
from joint import center
from second import LINES
from source import save

EXTRAS=EXTRA+' DDX3Y KDM5D USP9Y EIF1AY NLGN4Y TMSB4Y ZFY UTY PRKY DDX3X KDM5C USP9X EIF1AX NLGN4X TMSB4X ZFX KDM6A PRKX XIST TSIX PRKY SDHAP3 ENSG00000291079 DCX PAX7 PAX3 TBX1 FOXC1 FOXG1'.split()
GENES=list(dict.fromkeys(PR+sum(CONTEXT.values(),[])+EXTRAS))
ARMS=['SBMA_parental','SBMA_corrected','SCA1_parental','SCA1_corrected']

def match(a,k):
    # Keep one-to-one exact matches only, with the earlier FAM155A alias allowed.
    # Exclude cases in which one symbol and another ENSG row both refer to the same GeneID.
    keys=defaultdict(set)
    for j,(sym,g) in enumerate(zip(k.symbol,k.stable)):
        for s in [sym,g]:
            if isinstance(s,str) and s not in ['','-']:
                keys[s].add(j)
        if sym=='NALF1':keys['FAM155A'].add(j)
    move=np.array([next(iter(keys[s])) if len(keys[s])==1 else -1 for s in a.index])
    multi=pd.Index(move).duplicated(keep=False)&(move>=0)
    n=move.copy();n[multi]=-1
    valid=n>=0
    assert len(set(n[valid]))==valid.sum() and a.index.is_unique
    return n,dict(original_rows=len(a),ncbi_rows=len(k),shared=valid.sum(),
                  competing_rows=multi.sum(),ambiguous=sum(len(keys[s])>1 for s in a.index),
                  missing=sum(len(keys[s])==0 for s in a.index),unmapped_ncbi=k.symbol.isna().sum())

def read(folder,extra,cache,prior,acc):
    if acc=='GSE248085':
        a,meta,_=isogenic(folder)
    else:
        meta=metadata(prior,acc,prior_checked)
        assert meta.title.tolist()==[k+'_'+s for s in ['NT','P4'] for k in LINES]
        a=pd.read_table(Path(cache)/'second.tsv.gz',index_col=0,keep_default_na=False)
        assert a.shape[1]==len(meta)
    b,k=ncbi(extra,acc,meta)
    nm,report=match(a,k)
    return a,b,k,nm,report

def global_check(a,b,ind,meta,acc,result):
    good=ind>=0
    x,y=[np.log2(v+1) for v in [a.to_numpy()[good],b.to_numpy()[ind[good]]]]
    n=a.shape[1]
    for thresh in [0,10,100]:
        ok=(np.median(x,1)>=np.log2(thresh+1))&(np.median(y,1)>=np.log2(thresh+1))
        def relative(z):
            m=z[ok]-z[ok].mean(1,keepdims=True)
            return m-np.median(m,axis=0)
        ax=relative(x);by=relative(y)
        corr=np.corrcoef(ax.T,by.T)[:n,n:]
        fixed=np.diag(corr)
        rr,cc=linear_sum_assignment(-corr)
        assert np.array_equal(rr,np.arange(n))
        other=corr.copy()
        np.fill_diagonal(other,-np.inf)
        diff=fixed-other.max(1)
        drop=np.array([np.where((np.arange(n)[:,None]==i)&(np.arange(n)[None,:]==i),-1e6,corr)
                       for i in range(n)])
        opt=max(mat[linear_sum_assignment(-mat)].sum() for mat in drop)
        result['ncbi_groups'].append(dict(study=acc,threshold=thresh,**meta,n=n,used=ok.sum(),
             min_matched=fixed.min(),average_matched=fixed.mean(),num_unique_best=(diff>0).sum(),
             worst_gap=diff.min(),best_permutation_fixed_points=(rr==cc).sum(),
             margin_mean_vs_best_nonidentity=(fixed.sum()-opt)/n))

def extremes(counts,paired,groups,result):
    for scale in ['raw','scaled']:
        x=counts if scale=='raw' else counts/ratio_scale(counts)[0]
        other=paired if scale=='raw' else paired/ratio_scale(paired)[0]
        x=x[groups[0]]
        y=other[groups[1]]
        for j,label in enumerate(ARMS):
            ix=(np.arange(8)//2)==j
            for floor in [20,50,100,200]:
                for ratio in [5,10,20]:
                    def hit(t):
                        expected=t[:,~ix].min(1)
                        val=t[:,ix].mean(1)
                        return (expected>floor)&((expected+1)/(val+1)>ratio)
                    p=hit(x);q=hit(y)
                    if scale=='raw' and floor==100 and ratio==10:
                        for h in np.flatnonzero(p|q):
                            v=x[h];w=y[h]
                            result['ncbi_extreme_features'].append(dict(arm=label,original_label=groups[2][groups[0][h]],
                               author_pass=p[h],ncbi_pass=q[h],author_minimum_other=v[~ix].min(),
                               author_test_mean=v[ix].mean(),author_test_max=v[ix].max(),
                               ncbi_minimum_other=w[~ix].min(),ncbi_test_mean=w[ix].mean(),ncbi_test_max=w[ix].max()))

                    result['ncbi_extremes'].append(dict(scale=scale,arm=label,minimum_others_above=floor,
                            ratio_above=ratio,common=len(x),author=p.sum(),ncbi=q.sum(),intersection=(p&q).sum(),
                            judge_direction_from_all_six=(p&(y[:,ix].max(1)<y[:,~ix].min(1))).sum()))
    for j,label in enumerate(ARMS):
        ix=(np.arange(8)//2)==j
        z=counts[:,~ix].min(1)
        ok=(z>100)&((z+1)/(counts[:,ix].mean(1)+1)>10)
        result['ncbi_extreme_totals'].append(dict(arm=label,all_rows=len(counts),extreme=ok.sum(),
                      shared_extremes=ok[groups[0]].sum(),names=' '.join(groups[2][ok])))

def diagnostic(a,b,k,nm,out):
    good=nm>=0
    ia=np.flatnonzero(good);ib=nm[ia]
    k0=k.iloc[ib]
    for name,mat,ids in [('authors',a.to_numpy(),ia),('ncbi',b.to_numpy(),ib)]:
        for offset,arm in [(0,'SBMA'),(4,'SCA1')]:
            sub=mat[:,offset:offset+4]
            sf,m=ratio_scale(sub)
            x=sub[ids];y=x/sf
            z=np.log2(y+1)
            cases=z[:,:2];ctrl=z[:,2:]
            effect=cases.mean(1)-ctrl.mean(1)
            for coding in [True,False]:
                elig=k0.kind.eq('protein-coding').to_numpy() if coding else np.ones(len(k0),bool)
                for chromosome in list(map(str,range(1,23)))+['X','Y','Y_omit_RPS4Y1','MT']:
                    chrom=chromosome.split('_')[0]
                    t=elig&k0.chrom.eq(chrom).to_numpy()
                    if chromosome!=chrom:t=t&~k0.symbol.eq('RPS4Y1').to_numpy()
                    if not t.any():continue
                    for threshold in [0,10,50]:
                        ok=t&(np.median(x,1)>=threshold)
                        if not ok.any():continue
                        totals=y[ok].sum(0);pos=(x[ok]>0).sum(0)
                        out['ncbi_chromosomes'].append(dict(counts=name,arm=arm,coding=coding,chromosome=chromosome,
                            median_min=threshold,genes=ok.sum(),mean_detected_parental=pos[:2].mean(),
                            mean_detected_corrected=pos[2:].mean(),min_detected=pos.min(),sum_parental=totals[:2].mean(),
                            sum_corrected=totals[2:].mean(),ratio_sum=totals[:2].mean()/totals[2:].mean() if totals[2:].mean()>0 else np.nan,
                            ratio_median=2**np.median(effect[ok]),all_higher=(cases[ok].min(1)>ctrl[ok].max(1)).sum(),
                            all_lower=(cases[ok].max(1)<ctrl[ok].min(1)).sum(),above_tenfold=(effect[ok]>np.log2(10)).sum()))

def data_versions(a,b,acc):
    if acc=='GSE248085':
        for start,name in [(0,'SBMA'),(4,'SCA1')]:
            x=a[:,start:start+4];y=b[:,start:start+4]
            for (k,p,_),(l,q,_) in zip(versions(x),versions(y)):
                assert k==l
                yield name,k,x,y,p,q,2
    else:
        for typ in ['study','total','centered']:
            ok=np.median(a,1)>=10;ok2=np.median(b,1)>=10
            if typ=='study':
                u=center(np.log2(a+1),ok)
                v=np.log2(b/ratio_scale(b)[0]+1)
            if typ=='total':
                u=np.log2(a/a.sum(0)*1e6+.5)
                v=np.log2(b/b.sum(0)*1e6+.5)
            if typ=='centered':
                u=center(np.log2(a+1),ok)
                v=center(np.log2(b+1),ok2)
            for start,name in [(0,'NT'),(8,'P4')]:
                def ag(m):
                    z=m[:,start:start+8]
                    return np.c_[z[:,:6],z[:,6:].mean(1)]
                yield name,typ,ag(a),ag(b),ag(u),ag(v),4

def comparison(a,b,k,nm,acc,source,cache,out):
    ia=np.flatnonzero(nm>=0)
    ib=nm[ia]
    assert a.index[ia].is_unique
    d,_,_,_=common(cache)
    ref_lookup,_=common_map(d,a)
    amain=pd.Series(False,index=a.index)
    hit=ref_lookup>=0
    amain.iloc[ref_lookup[hit]]=d.main.to_numpy()[hit]
    main=amain.to_numpy()[ia]
    sets={key:(labels,np.ones(len(labels))) for key,labels in CONTEXT.items()}
    for name,t in panels(source,d):
        sets[name]=(d.loc[t.index,'key'].tolist(),t.to_numpy())
    target_rows=[]
    for name in GENES:
        checks=[name]+(['NALF1'] if name=='FAM155A' else [])
        ix=[a.index.get_loc(c) for c in checks if c in a.index]
        if len(ix)!=1 or nm[ix[0]]<0:
            out['ncbi_missing'].append(dict(study=acc,symbol=name,author_labels=len(ix),
                   ncbi_alias_candidates=k.symbol.isin(checks).sum(),
                   ncbi_id_candidates=k.stable.isin(checks).sum()))
            continue
        target_rows.append((name,ix[0]))
    for arm,version,raw1,raw2,x,y,n in data_versions(a.to_numpy(),b.to_numpy(),acc):
        mark=dict(study=acc,arm=arm,scale=version)
        def effect(m):
            return m[:,:n].mean(1)-m[:,n:].mean(1)
        def obs(m):
            z=m[:n,None]-m[None,n:]
            return dict(ratio=2**z.mean(),higher=(z>1.e-12).sum(),lower=(z< -1.e-12).sum(),
                        comparisons=z.size,minimum_ratio=2**z.min(),maximum_ratio=2**z.max())
        x1=effect(x)[ia];y1=effect(y)[ib]
        for thresh in [0,10,100]:
            mask=(np.median(raw1[ia],1)>=thresh)&(np.median(raw2[ib],1)>=thresh)
            for context,sel in [('all',mask),('coding',mask&k.kind.iloc[ib].eq('protein-coding').to_numpy()),('earlier',mask&main)]:
                p1=x1[sel];q1=y1[sel]
                out['ncbi_agreement'].append(dict(**mark,universe=context,minimum=thresh,total=sel.sum(),
                     same=(p1*q1>0).sum(),opposite=(p1*q1<0).sum(),ties=(p1*q1==0).sum(),
                     rho=spearmanr(p1,q1).statistic,median_abs_log2_difference=np.median(abs(p1-q1)),
                     diff_above_one=(abs(p1-q1)>1).sum()))
        for sym,i in target_rows:
            j=nm[i]
            for label,r,s,idx in [('study',raw1,x,i),('ncbi',raw2,y,j)]:
                vec=r[idx]
                out['ncbi_targets'].append(dict(**mark,analysis=label,symbol=sym,original_label=a.index[i],
                     ncbi_id=k.index[j],ncbi_symbol=k.symbol.iloc[j],
                     case_mean=vec[:n].mean(),control_mean=vec[n:].mean(),minimum=vec.min(),
                     **obs(s[idx])))
        for name,(genes,w) in sets.items():
            alias={'FAM155A':'NALF1'} if 'NALF1' in a.index and 'FAM155A' not in a.index else {}
            ids=a.index.get_indexer([alias.get(g,g) for g in genes])
            ok=(ids>=0)&(nm[ids]>=0)
            ids=ids[ok];sgn=w[ok]
            if len(ids)==0 or (sgn>0).sum()==0 or ((w<0).any() and (sgn<0).sum()==0):continue
            weights=sgn/(sgn>0).sum()
            if (sgn<0).any():weights[sgn<0]=-1/(sgn<0).sum()
            for label,r,s,t in [('study',raw1,x,ids),('ncbi',raw2,y,nm[ids])]:
                v=weights @ s[t]
                out['ncbi_panels'].append(dict(**mark,analysis=label,panel=name,
                      total=len(w),shared=len(ids),minimum_ten=(r[t].min(1)>=10).sum(),
                      positive=(sgn>0).sum(),negative=(sgn<0).sum(),**obs(v)))
def run(folder,extra,source,cache,prior,out):
    result=defaultdict(list)
    for acc in ['GSE248085','GSE142612']:
        a,b,k,ind,meta=read(folder,extra,cache,prior,acc)
        global_check(a,b,ind,meta,acc,result)
        if acc=='GSE248085':
            good=np.flatnonzero(ind>=0)
            extremes(a.to_numpy(),b.to_numpy(),[good,ind[good],a.index],result)
            diagnostic(a,b,k,ind,result)
        comparison(a,b,k,ind,acc,source,cache,result)
    for name,rows in result.items():
        save(out,name,rows)
if __name__=='__main__':
    run(*sys.argv[1:])
