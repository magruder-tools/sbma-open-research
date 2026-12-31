"""Study-pair and individual-level similarity diagnostics for two public mouse deposits."""
from pathlib import Path
from collections import defaultdict,Counter
import itertools,sys,re,gzip
import pandas as pd
import numpy as np
from scipy.stats import rankdata
from axis import pairs,preprocessing,A,B,allsamples,categories,subset
from cord import prior_checked
from source import save

PERMS=np.array(list(itertools.permutations(range(3))))
I=np.arange(3)
GRID=np.array(list(itertools.product(range(6),repeat=2)))
def chroms(folder,index):
    ch=defaultdict(set)
    types=defaultdict(set)
    lengths=defaultdict(set)
    with gzip.open(prior_checked(folder,'mouse.gene_sums.M023.gtf.gz'),'rt') as f:
        for row in f:
            fields=row.rstrip().split('\t')
            a=dict(re.findall(r'(\S+) "([^"]+)"',fields[8]))
            if 'gene_name' not in a:continue
            name=a['gene_name']
            ch[name].add(fields[0])
            types[name].add(a.get('gene_type'))
            lengths[name].add(int(fields[5]))
    def unique(z):return next(iter(z)) if len(z)==1 else None
    return pd.DataFrame({'chrom':[unique(ch[g]) for g in index],'biotype':[unique(types[g]) for g in index],
               'length':[unique(lengths[g]) for g in index]},index=index)

def triples(meta):
    v={}
    for (s,age,k),d in meta.groupby(['series','age','group'],sort=False):
        n=('A' if s==A else 'B')+'_'+age+'_'+k
        assert d.rep.tolist()==[1,2,3]
        v[n]=d.index.tolist()
    assert len(v)==14
    return v

def center(y):return y-y.mean(1,keepdims=True)
def cosine(x,y):
    num=x.T @ y
    denom=np.sqrt((x*x).sum(0)[:,None]*(y*y).sum(0))
    return num/denom
def cor(x,y):
    return cosine(x-x.mean(0),y-y.mean(0))
def matrix(x,y,include_ranks=True):
    assert x.shape==y.shape and x.shape[1]==3
    dif=x[:,:,None]-y[:,None,:]
    m=dict(cos=cosine(x,y),pearson=cor(x,y),negative_mad=-np.median(abs(dif),axis=0),
           negative_rms=-np.sqrt((dif**2).mean(0)),sign=((x[:,:,None]*y[:,None,:])>1e-12).mean(0))
    if include_ranks:m['spearman']=cor(rankdata(x,axis=0),rankdata(y,axis=0))
    return m

def summary(m):
    q=m[I,PERMS].mean(1)
    a=q[0]
    row=np.diag(m)-np.where(np.eye(3,dtype=bool),-np.inf,m).max(axis=1)
    col=np.diag(m)-np.where(np.eye(3,dtype=bool),-np.inf,m).max(axis=0)
    return dict(diag=a,other=(m.sum()-np.trace(m))/6,at_least_tied=(q>=a-1.e-11).sum(),
                assignments=len(q),best=''.join(str(i+1) for i in PERMS[np.argmax(q)]),
                best_score=q.max(),next_gap=a-q[1:].max(),
                row_matches=(row>1.e-11).sum(),column_matches=(col>1.e-11).sum(),
                joint_matches=(np.minimum(row,col)>1.e-11).sum(),min_margin=min(row.min(),col.min())),q

def pair_table(dm,xn,yn,base,save_to):
    for i,j in itertools.product(I,repeat=2):
        save_to.append(dict(**base,sample_a=xn[i],sample_b=yn[j],matched=i==j,
                **{k:v[i,j] for k,v in dm.items()}))

def score_model(name,z,v,results,arms,detail):
    tags=[('A_P7_'+k,'B_P7_'+k) for k in ['WT','AR97Q']]
    tables=defaultdict(list)
    for a,b in tags:
        x=z[v[a]].to_numpy()
        y=z[v[b]].to_numpy()
        # Ties in the uncentered TPM log comparison are separately enumerated.
        good=(np.diff(np.sort(x,axis=1),axis=1)>1.e-11).all(1)&(np.diff(np.sort(y,axis=1),axis=1)>1.e-11).all(1)
        eq=(np.argsort(x,axis=1)==np.argsort(y,axis=1)).all(1)
        rev=(np.argsort(x,axis=1)==np.argsort(y,axis=1)[:,::-1]).all(1)
        same=(((x[:,0]-x[:,1])*(y[:,0]-y[:,1]))>1.e-12).astype(int)
        for i,j in [(0,2),(1,2)]:same+=((x[:,i]-x[:,j])*(y[:,i]-y[:,j]))>1.e-12
        b0=dict(model=name,arm=a.split('_')[-1],genes=len(x))
        results['mouse_pair_rank'].append(dict(**b0,untied=good.sum(),same_order=(eq&good).sum(),
                  reverse_order=(rev&good).sum(),concordant_pairs=same[good].sum(),
                  pairs_examined=3*good.sum(),same_fraction=eq[good].mean() if good.any() else np.nan))
        for ref in ['arm','study','none']:
            if ref!='arm' and not detail:continue
            if ref=='none':
                u=x;t=y
            elif ref=='study':
                u=x-z[arms[0]].to_numpy().mean(1,keepdims=True)
                t=y-z[arms[1]].to_numpy().mean(1,keepdims=True)
            else:
                u=center(x);t=center(y)
            m=matrix(u,t)
            key=dict(**b0,center=ref)
            if detail:pair_table(m,v[a],v[b],key,results['mouse_pair_individual'])
            for metric,mat in m.items():
                r,q=summary(mat)
                tables[ref,metric].append((r,q))
                results['mouse_pair_assignment'].append(dict(**key,score=metric,**r))
    for (ref,metric),t in tables.items():
        assert len(t)==2
        x,y=t
        a,b=x[0],y[0]
        q=(x[1][GRID[:,0]]+y[1][GRID[:,1]])/2
        results['mouse_pair_both'].append(dict(model=name,genes=len(z),center=ref,score=metric,
             matched=q[0],other=(a['other']+b['other'])/2,at_least_tied=(q>=q[0]-1.e-11).sum(),
             assignments=len(q),next_gap=q[0]-q[1:].max(),match_a=a['row_matches']+b['row_matches'],
             match_b=a['column_matches']+b['column_matches'],mutual=a['joint_matches']+b['joint_matches']))

def background(z,v,results):
    for a,b in itertools.combinations(v,2):
        x=center(z[v[a]].to_numpy())
        y=center(z[v[b]].to_numpy())
        m=matrix(x,y)
        r=summary(m['cos'])[0]
        expected=a in ['A_P7_WT','A_P7_AR97Q'] and a.replace('A_P7_','B_P7_')==b
        results['mouse_pair_arm_pairs'].append(dict(first=a,second=b,expected=expected,
             **r,top_pearson=summary(m['pearson'])[0]['best_score'],top_spearman=summary(m['spearman'])[0]['best_score']))
        pair_table(m,v[a],v[b],dict(first=a,second=b,expected=expected),results['mouse_pair_all_individual'])

def models(x,d,mask,meta,folder,source):
    a=chroms(folder,d.index)
    idx=mask[mask].index
    med=d.loc[idx,meta.age.eq('P7')&meta.group.isin(['WT','AR97Q','T','ARASO'])].median(1)
    assert len(idx)==14713
    yield 'primary',x.loc[idx],True
    yield 'raw',np.log2(d.loc[idx]+.5),True
    for p in [.1,1]:
        yield 'raw_'+str(p),np.log2(d.loc[idx]+p),False
    for left,right in [(1,5),(5,20),(20,100),(100,np.inf)]:
        yield 'abundance_'+str(left),x.loc[med.index[(med>=left)&(med<right)]],True
    for h in range(1,20):
        yield 'chromosome_'+str(h),x.loc[mask&a.chrom.eq('chr'+str(h))],False
    yield 'coding',x.loc[mask&a.biotype.eq('protein_coding')],False
    yield 'coding_1kb',x.loc[mask&a.biotype.eq('protein_coding')&(a.length>=1000)],False
    yield 'noncoding_or_multiple',x.loc[mask&~a.biotype.eq('protein_coding')],False
    spread=x.loc[idx,meta.age.eq('P7')&meta.group.isin(['WT','AR97Q'])].std(1)
    for cutoff in [.5,.9,.99]:
        yield 'remove_variable_'+str(cutoff),x.loc[spread.index[spread<=spread.quantile(cutoff)]],False
    for key,genes in subset(source,d).items():
        ids=idx.intersection(genes)
        if len(ids)>=5:yield 'panel_'+key,x.loc[ids],False

def run(folder,other,source,out):
    meta,records,d=allsamples(folder,other)
    v=triples(meta)
    arms=[v[k+'_P7_WT']+v[k+'_P7_AR97Q'] for k in 'AB']
    _,mask,x=next(preprocessing(d,meta,categories(folder,d.index)))
    results=defaultdict(list)
    for name,z,detail in models(x,d,mask,meta,folder,source):
        score_model(name,z,v,results,arms,detail)
        if name=='primary':background(z,v,results)
    for k,rows in results.items():save(out,k,rows)
if __name__=='__main__':run(*sys.argv[1:])
