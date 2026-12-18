"""X12g robustness. Post hoc, same 13 chromosomes and same 12 mouse libraries."""
import sys,os
from pathlib import Path
import numpy as np,pandas as pd
from scipy.special import expit
from extension import table,write,root
from vote_model import get
targets=['W_ref','D_AJ','T_AJ']
sources=['W_AJ','D_ref','T_ref','DT_ref','external_muscle','diet_ref_label','diet_AJ_label',
         'hippocampus_AJ','MN1','NSC34','N2a']
def remove_recurrent(frame,tracks):
    groups={r['run']:r['group'] for r in table('reads.tsv') if r['GSE']=='193539'}
    assert len(groups)==12
    u=pd.concat([pd.read_csv(tracks/(run+'.digest'),sep='\t',names=['run','read','tile','id','allele','digest']) for run in sorted(groups)],ignore_index=True)
    u['group']=u.run.map(groups)
    assert u['group'].notna().all()
    w=u.group.eq('W')
    shared=set(u.digest[w])&set(u.digest[~w])
    taken=u.digest.isin(shared)
    clean=frame.copy()
    for group in 'WDT':
        for a,tag in [(0,'_ref'),(1,'_AJ')]:
            ix=(u.allele==a)&(u.group==group)
            def count(ix):return u.loc[ix,'id'].value_counts().reindex(frame.index,fill_value=0)
            assert (frame[group+tag]==count(ix)).all()
            clean[group+tag]=count(ix&~taken)
    clean['DT_ref']=clean.D_ref+clean.T_ref
    return clean
def thinning(frame,label):
    r=np.random.default_rng(12182026)
    t=frame[['chr','gene']+sources+targets].copy()
    t['size']=1
    a=t.groupby(['chr','gene'],as_index=False).sum()
    chrom=a.chr.to_numpy()
    def train(k):return k.sum()-np.bincount(chrom,weights=k)[chrom]
    n=a['size'].to_numpy()
    baseline=(n/train(n))[:,None]
    Y=a[targets].to_numpy()
    T=np.stack([train(k) for k in Y.T],axis=1)
    def bits(x):
        mu=(.7*(x/train(x))[:,None]+.3*baseline)
        return (Y*np.log2(mu/baseline)-T*(mu-baseline)/np.log(2)).sum(axis=0)/Y.sum(axis=0)
    records=[]
    for h in sources:
        raw=a[h].to_numpy(dtype='int64')
        votes=np.repeat(np.arange(len(raw)),raw)
        for depth in [0,1900,5500,40000]:
            if depth>len(votes):continue
            def draw():return np.bincount(r.choice(votes,size=depth,replace=False),minlength=len(raw))
            x=np.array([bits(draw()) for j in range(200)]) if depth else bits(raw)[None,:]
            for i,k in enumerate(targets):
                z=x[:,i]
                records.append(dict(filter=label,predictor=h,depth=depth or 'full',target=k,observed=Y[:,i].sum(),
                  source_votes=raw.sum(),reps=len(z),mean=z.mean(),sd=z.std(),q05=np.quantile(z,.05),q95=np.quantile(z,.95)))
    return records
def conditional(frame,label):
    records=[]
    for target,own,src in [('W_ref','W_AJ','DT_ref'),('D_AJ','D_ref','W_AJ'),('T_AJ','T_ref','W_AJ')]:
        a=frame[(frame[target]+frame[own])>0]
        n=(a[target]+a[own]).to_numpy()
        y=a[target].to_numpy()
        c=a.chr.to_numpy()
        typ=(4*a.ref+a.candidate).to_numpy()
        cov=np.eye(16)[typ][:,[i for i in range(16) if i%5]]
        base=np.column_stack([np.ones(len(a)),cov,np.log1p(n),np.log1p(n)**2])
        for extra in [None,src,'external_muscle','MN1','NSC34','N2a']:
            x=base if extra is None else np.column_stack([base,np.log1p(a[extra].to_numpy())])
            scores=[];coef=[]
            for k in sorted(set(c)):
                tr=c!=k
                A=x[tr];N=n[tr];Y=y[tr]
                def f(b):
                    p=A @ b
                    loss=N @ np.logaddexp(0,p)-Y @ p+.5*(b[1:] @ b[1:])
                    grad=A.T @ (N*expit(p)-Y)+np.r_[0,b[1:]]
                    return loss,grad
                start=np.zeros(x.shape[1]);start[0]=np.log(Y.sum()/(N-Y).sum())
                b=start
                for step in range(100):
                    loss,g=f(b)
                    if abs(g).max()<1e-6:break
                    u=expit(A @ b)
                    H=A.T @ ((N*u*(1-u))[:,None]*A) + np.diag(np.r_[0,np.ones(len(b)-1)])
                    d=np.linalg.solve(H,g)
                    for j in range(30):
                        candidate=b-d/2**j
                        if f(candidate)[0]<=loss+1e-11:break
                    b=candidate
                assert abs(f(b)[1]).max()<1e-5
                p=x[~tr] @ b
                scores.append((y[~tr] @ p-n[~tr] @ np.logaddexp(0,p))/np.log(2))
                coef.append(b[-1])
            s=np.array(scores)
            if extra is None:ref=s
            z=s-ref
            records.append(dict(filter=label,target=target,sites=len(a),n=n.sum(),observed=y.sum(),addition=extra or 'none',
                   coefficient_min=min(coef) if extra else '',coefficient_max=max(coef) if extra else '',
                   bits=s.sum(),gain=z.sum(),positive=(z>0).sum(),min_drop_one=z.sum()-z.max()))
    return records
def main(work,tracks,out):
    for path in [work,tracks,out]:assert path!=root and root not in path.parents
    os.chdir(work)
    full=get()
    clean=remove_recurrent(full,tracks)
    thin=[];cond=[]
    for tag,a in [('all',full),('exclude_shared',clean),('strict_exclude_shared',clean[clean.strict])]:
        thin+=thinning(a,tag)
        cond+=conditional(a,tag)
    for k,x in [('thinning',thin),('conditional',cond)]:write(x,out/('x12_'+k+'.csv'))
    old=pd.read_csv(out/'x12_prediction.csv').query("selection=='primary' and level=='gene' and smooth==0.3")
    compare=old.merge(pd.DataFrame(thin).query("filter=='all' and depth=='full'"),on=['target','predictor'],validate='1:1')
    assert len(compare)==33 and np.allclose(compare.bits_per_vote,compare['mean'],atol=1e-8)
if __name__=='__main__':main(*(Path(p).resolve() for p in sys.argv[1:]))
