"""X12g. Predict mouse minority-base counts from expression coverage on held-out chromosomes."""
from pathlib import Path
import sys,os
import numpy as np,pandas as pd
from extension import root,read,write,six,mapping,counts

def get():
    sites=pd.read_csv('rb31.tsv',sep='\t',names=['id','chr','pos','gene','ref','candidate'],index_col=0)
    sites=sites[~sites.chr.isin(six)].join(mapping()[['strict']])
    first=read('counts.tsv')
    w=read('w_full.tsv')
    dt=read('dt_full.tsv')
    for label,d in [('W',w)]+list(dt.groupby('group')):
        t=counts(d)
        sites[label+'_ref']=t.b.reindex(sites.index,fill_value=0)
        sites[label+'_AJ']=t.a.reindex(sites.index,fill_value=0)
    sites['DT_ref']=sites.D_ref+sites.T_ref
    mn=pd.concat([read(k+'.31.tsv') for k in ['SRR6829626','SRR6829632']],ignore_index=True)
    for label,x in [('external_muscle',first[first.study.isin(['166655','185977'])]),
               ('diet_ref_label',first[first.group=='C57BL/6J']),('diet_AJ_label',first[first.group=='A/J']),
               ('hippocampus_AJ',first[first.group=='hippo_A/J']),('MN1',mn),
               ('NSC34',first[first.group=='NSC34']),('N2a',first[first.group=='N2a'])]:
        sites[label]=counts(x).n.reindex(sites.index,fill_value=0)
    return sites
def score(frame,label,level):
    out=[];bychr=[];detail=[]
    predictors=['W_AJ','D_ref','T_ref','DT_ref','external_muscle','diet_ref_label','diet_AJ_label',
                'hippocampus_AJ','MN1','NSC34','N2a']
    targets=['W_ref','D_AJ','T_AJ']
    a=frame[predictors+targets+['chr','gene']].copy()
    a['size']=1
    if level=='gene':a=a.groupby(['chr','gene'],as_index=False).sum()
    X=a[predictors].to_numpy(dtype=float)
    y=a[targets].to_numpy(dtype=float)
    n=a['size'].to_numpy(dtype=float)
    chrom=a.chr.to_numpy()
    assert len(set(chrom))==13
    for smoothing in [.1,.3,.5]:
        scores=np.zeros((len(a),len(targets),len(predictors)))
        fitted=np.zeros_like(scores)
        for c in sorted(set(chrom)):
            test=chrom==c
            train=~test
            obs=y[test,:,None]
            total=y[train].sum(0)[None,:,None]
            reference=X[train].sum(0)[None,None,:]
            baseline=n[test,None,None]*total/n[train].sum()
            mu=(1-smoothing)*X[test,None,:]*total/reference+smoothing*baseline
            points=((obs*np.log(mu/baseline))-(mu-baseline))/np.log(2)
            scores[test]=points;fitted[test]=mu
            if smoothing==.3:
                for i,k in enumerate(targets):
                    for j,h in enumerate(predictors):
                        bychr.append(dict(selection=label,level=level,target=k,predictor=h,chr=c,
                           observed=obs[:,i,0].sum(),predicted=mu[:,i,j].sum(),bits=points[:,i,j].sum(),
                           scale=total[0,i,0]/reference[0,0,j]))
        for i,k in enumerate(targets):
            tot=y[:,i].sum()
            err=predictors.index(k[0]+('_AJ' if k=='W_ref' else '_ref'))
            for j,h in enumerate(predictors):
                row=dict(selection=label,level=level,target=k,predictor=h,smooth=smoothing,units=len(a),sites=int(n.sum()),
                    observed=tot,predicted=fitted[:,i,j].sum(),source_votes=X[:,j].sum(),active_reference=(X[:,j]>0).sum(),
                    bits_per_vote=scores[:,i,j].sum()/tot)
                out.append(row)
                if level=='gene' and smoothing==.3 and h in (['D_ref','T_ref','DT_ref'] if k=='W_ref' else ['W_AJ']):
                    g=scores[:,i,j]-scores[:,i,err]
                    x=np.array([g[chrom==c].sum() for c in sorted(set(chrom))])
                    detail.append(dict(**row,bits_over_own=g.sum(),positive_chromosomes=(x>0).sum(),
                        min_drop_chrom=g.sum()-x.max(),min_drop_gene=g.sum()-g.max(),
                        min_drop_5genes=g.sum()-np.sort(g)[-5:].sum()))
    return out,bychr,detail
def run(work,out):
    for d in [work,out]:assert root!=d and root not in d.parents
    os.chdir(work)
    frame=get()
    main=[];parts=[];critical=[];rates=[]
    for label,t in [('primary',frame),('strict',frame[frame.strict])]:
        for level in ['site','gene']:
            v,c,d=score(t,label,level)
            main+=v;parts+=c;critical+=d
        source=t.W_AJ.sum()
        d1=t.D_AJ.sum()/source/3
        t1=t.T_AJ.sum()/source/5
        rates.append(dict(filter=label,W_AJ=source,D_AJ=t.D_AJ.sum(),T_AJ=t.T_AJ.sum(),
          W_ref=t.W_ref.sum(),D_ref=t.D_ref.sum(),T_ref=t.T_ref.sum(),D_per_library=d1*4,T_per_library=t1*4,
          symmetric_prediction_for_W=4*(d1*t.D_ref.sum()+t1*t.T_ref.sum())))
    for name,rows in [('prediction',main),('chromosomes',parts),('score_sensitivity',critical),('symmetry',rates)]:
        write(rows,out/('x12_'+name+'.csv'))
if __name__=='__main__':run(*(Path(p).resolve() for p in sys.argv[1:]))
