"""Test exact complete fragment matches in the two sets of twelve libraries.
Original paired strings in order, held transiently in RAM. Only aggregates are saved.
"""
import sys,itertools,hashlib,tempfile,gzip
from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd
from sra_blocks import File,check_runs,HERE,NUM
from source import save
from read_union import joined

def controls(rest=False):
    meta=pd.read_csv(HERE/'results'/'cord_ledger.csv')
    runs=pd.read_csv(HERE/'results'/'cord_runs.csv')
    names=['ScrambleASO','Rest4ASO','Scramble','RestASO3'] if rest else ['WT','AR97Q']
    z=meta.loc[meta.age.eq('P7') & meta.group.isin(names),['gsm','series','group','rep','label']]
    z=z.merge(runs[['gsm','run']],validate='one_to_one',on='gsm')
    assert len(z)==12 and z.gsm.is_unique
    assert z.rep.tolist()==[1,2,3]*4
    if rest:
        assert z.group.tolist()==sum(([g]*3 for g in names),[])
        z['group']=['scramble']*3+['active']*3+['scramble']*3+['active']*3
    else:assert z.group.tolist()==(['WT']*3+['AR97Q']*3)*2
    return z

def full(key,original,source=None):
    with tempfile.TemporaryDirectory() as tmp:
        f=File(key,tmp if source is None else source)
        if source is None:f.prepare()
        assert len(f.windows)==3
        it=f.each()
        blocks=[]
        for i,(a,b) in enumerate(f.windows):
            prev=original.loc[key,i+1]
            assert a==prev.row_start and b==prev.row_end
            digest=hashlib.sha256()
            z=Counter()
            for pair in itertools.islice(it,NUM):
                assert len(pair)==202
                digest.update(pair)
                z[pair]+=1
            assert digest.hexdigest()==prev.concatenated_read_sha256
            assert len(z)==prev.distinct_pairs and z.total()==NUM
            blocks.append(z)
        assert next(it,None) is None
        return blocks

def targeted(key,original,source):
    # This sensitivity uses the inclusive, deliberately broad 87-label cache.
    table=pd.read_csv(Path(source)/key/'selection.csv').set_index('block')
    blocks=[]
    for i in range(1,4):
        z=Counter()
        digest=hashlib.sha256()
        row=table.loc[i]
        assert row.reads_sha256==original.loc[key,i].concatenated_read_sha256
        with gzip.open(Path(source)/key/(str(i)+'.bin.gz'),'rb') as stream:
            for pair in stream:
                assert len(pair)==203 and pair[-1:]==b'\n'
                digest.update(pair[:-1])
                z[pair[:-1]]+=1
        assert z.total()==row.chosen and digest.hexdigest()==row.selected_sha256
        blocks.append(z)
    return blocks

def score(x,y,hist=None):
    shared=x.keys() & y.keys()
    common=len(shared)
    a=sum(min(x[k],y[k]) for k in shared)
    u=sum(x[k]==1 and y[k]==1 for k in shared)
    acgt=sum(b'N' not in k for k in shared)
    data=dict(n_a=x.total(),n_b=y.total(),distinct_a=len(x),distinct_b=len(y),
            common=common,no_n=acgt,common_including_multiplicity=a,once_each=u,
            jaccard=common/(len(x)+len(y)-common),
            common_per_million=common*1.e6/np.sqrt(len(x)*len(y)))
    if hist is not None:
        private=[k for k in shared if hist[k]==2]
        data.update(two_libraries_only=len(private),two_libraries_once=sum(x[k]==1 and y[k]==1 for k in private),
                two_libraries_no_n=sum(b'N' not in k for k in private),
                two_per_million=len(private)*1.e6/np.sqrt(len(x)*len(y)),
                common_three_to_five=sum(3<=hist[k]<=5 for k in shared),
                common_six_or_more=sum(hist[k]>=6 for k in shared))
        assert common==data['two_libraries_only']+data['common_three_to_five']+data['common_six_or_more']
    return data

def run(out,mode='full',source=None):
    rest=mode.startswith('rest_')
    mode=mode.removeprefix('rest_')
    assert mode in ['full','targeted']
    read=full if mode=='full' else targeted
    original=joined(HERE/'results','blocks').set_index(['run','block'])
    c=controls(rest)
    saved=[]
    by_run=[];within=[]
    for r in c.itertuples():
        z=None
        for i in range(3):
            try:
                z=read(r.run,original,source)
                break
            except Exception as e:
                print(r.run,type(e).__name__,str(e)[:120],flush=True)
                if i==2:raise
        for a,b in itertools.combinations(range(3),2):
            within.append(dict(gsm=r.gsm,run=r.run,first=a+1,second=b+1,**score(z[a],z[b])))
        t=z[0]
        for v in z[1:]:t.update(v)
        saved.append(t)
        by_run.append(dict(gsm=r.gsm,run=r.run,total=t.total(),distinct=len(t),
                           once=sum(k==1 for k in t.values()),highest_multiplicity=max(t.values())))
        print(r.run,t.total(),len(t),flush=True)
    hist=Counter()
    for a in saved:hist.update(a.keys())
    cross=[]
    for i,j in itertools.combinations(range(len(c)),2):
        a,b=c.iloc[i],c.iloc[j]
        if a.series==b.series:cat='same_series'
        elif a.group!=b.group:cat='other_condition' if rest else 'other_genotype'
        elif a.rep==b.rep:cat='number_match'
        else:cat='other_number'
        if rest and cat in ('number_match','other_number'):cat=a.group+'_'+cat
        cross.append(dict(gsm_a=a.gsm,gsm_b=b.gsm,same_series=a.series==b.series,
           same_group=a.group==b.group,same_number=a.rep==b.rep,comparison=cat,**score(saved[i],saved[j],hist)))
    assert len(cross)==66
    assert sum(d['common'] for d in cross)==sum(k*(k-1)//2 for k in hist.values())
    assert sum(d['two_libraries_only'] for d in cross)==sum(k==2 for k in hist.values())
    outname='overlap_'+('rest_' if rest else '')+mode+'_'
    save(out,outname+'pairs',cross)
    save(out,outname+'within',within)
    save(out,outname+'libraries',by_run)
    rows=[]
    for k,t in pd.DataFrame(cross).groupby('comparison',sort=True):
        for metric in ['common','common_including_multiplicity','once_each','jaccard','common_per_million','two_libraries_only',
                  'two_libraries_once','two_libraries_no_n','two_per_million','common_three_to_five','common_six_or_more']:
            x=t[metric]
            rows.append(dict(category=k,quantity=metric,pairs=len(x),minimum=x.min(),median=x.median(),maximum=x.max()))
    save(out,outname+'summary',rows)
if __name__=='__main__':run(*sys.argv[1:])
