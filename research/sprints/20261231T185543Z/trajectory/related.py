"""Public file and count audit of two additional human motor neuron deposits."""
import csv,gzip,sys,re,tarfile,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from source import checked,save
from transfer import lists,weights
from estimates import tables
from consensus import pick
from joint_space import tables as common
from ipsc_load import load,COLS,FIELDS
from second import SETS
from nuclei import checked as prior_checked

PR='PRKG1 ARHGEF4 KCNIP4 NRXN3 CNTNAP2 GRIP1 ASIC2 FAM155A MID1 AR FAM135B UTS2 CALCA CALCB UTS2B UTS2R UCN VIP CHMP7'.split()
CONTEXT=dict(SETS,
            pair=['KCNIP4','NRXN3'],
            identity=['MNX1','ISL1','ISL2'],
            cholinergic=['CHAT','SLC18A3','SLC5A7'],
            vascular='PECAM1 VWF EMCN CDH5 KDR CLDN5'.split(),
            mural='RGS5 CSPG4 PDGFRB ACTA2 TAGLN MYH11'.split(),
            sensory='PRPH POU4F1 ISL1 NTRK1 NTRK2 NTRK3'.split(),
            glial='SOX10 OLIG2 GFAP S100B PLP1 MBP'.split())

def metadata(folder,acc,read=checked):
    with gzip.open(read(folder,acc+'_series_matrix.txt.gz'),'rt') as stream:
        rows=[r for r in csv.reader(stream,delimiter='\t') if r and r[0].startswith('!Sample_')]
    def get(k):
        u,=[r[1:] for r in rows if r[0]=='!Sample_'+k]
        return u
    d=pd.DataFrame({'gsm':get('geo_accession'),'title':get('title')})
    for r in rows:
        if r[0]=='!Sample_characteristics_ch1':
            key=r[1].split(': ',1)[0]
            if key in d.columns:key+='_2'
            assert key not in d.columns
            d[key]=[x.split(': ',1)[1].strip().strip('"') if ': ' in x else '' for x in r[1:]]
        if r[0]=='!Sample_supplementary_file_1':
            d['file']=[x.split('/')[-1] for x in r[1:]]
        if r[0]=='!Sample_relation':
            d[r[1].split(':')[0]]=[v.split('/')[-1].split('=')[-1] for v in r[1:]]
    return d

def ena(folder,d,project):
    e=pd.read_table(checked(folder,project+'_links.tsv'),keep_default_na=False)
    assert e.run_accession.is_unique and e.study_accession.eq(project).all()
    assert d.gsm.is_unique and set(e.sample_alias)==set(d.gsm)
    u=d.set_index('gsm').reindex(e.sample_alias)
    for k,f in [('BioSample','sample_accession'),('SRA','experiment_accession'),('title','sample_title')]:
        assert (u[k].to_numpy()==e[f].to_numpy()).all(),k
    assert e.library_strategy.eq('RNA-Seq').all()
    return e

def isogenic(folder):
    g='GSE248085'
    d=metadata(folder,g)
    assert d.gsm.tolist()==['GSM'+str(i) for i in range(7905781,7905789)]
    assert d.title.str.startswith('Isogenic').tolist()==[False,False,True,True]*2
    assert np.array_equal(d.title.str.contains('SBMA'),np.arange(8)<4)
    assert d['cell line'].nunique()==2 and d.treatment.nunique()==1
    assert pd.factorize(d['cell line'])[0].tolist()==[0]*4+[1]*4
    assert pd.factorize(d.genotype)[0].tolist()==[0,0,1,1,2,2,3,3]
    e=ena(folder,d,'PRJNA1041748')
    assert len(e)==8
    labels=['SBMA_MN','PE_C_AR_MN','SCA1_MN','PE_C_ATXN1_MN']
    fields=[name+'_'+str(i) for name in labels for i in [1,2]]
    cols=[]
    with tarfile.open(checked(folder,g+'_RAW.tar')) as t:
        assert set(t.getnames())==set(d.file)
        for j,name in enumerate(d.file):
            f=fields[j]
            assert name==d.gsm.iloc[j]+'_'+f+'.txt.gz'
            z=pd.read_csv(t.extractfile(name),compression='gzip',sep=' ',index_col=0,keep_default_na=False)
            assert z.columns.tolist()==['Geneid',f] and z.index.to_list()==list(range(1,len(z)+1))
            if j==0:idx=z.Geneid
            assert idx.equals(z.Geneid) and z.Geneid.is_unique
            cols.append(z[f].to_numpy(float))
    a=np.array(cols).T
    assert np.isfinite(a).all() and (a>=0).all() and np.array_equal(a,np.rint(a))
    return pd.DataFrame(a,index=idx,columns=fields),d,e

def common_map(d,a):
    # Mixed identifier input. Prefer exact IDs, allow unambiguous symbols, flag dual matches.
    ids=pd.Index(a.index)
    assert ids.is_unique
    one=ids.get_indexer(d.index)
    other=ids.get_indexer(d.key)
    alias=ids.get_indexer(d.key.replace({'FAM155A':'NALF1'}))
    alt=np.where(other>=0,other,alias)
    use=np.where(one>=0,one,alt)
    dual=((one>=0)&(alt>=0)&(one!=alt))|((other>=0)&(alias>=0)&(other!=alias))
    use[dual]=-1
    assert len(np.unique(use[use>=0]))==(use>=0).sum()
    return use,dict(genes=len(d),exact_ids=(one>=0).sum(),symbol_hits=(other>=0).sum(),
              ambiguous=dual.sum(),mapped=(use>=0).sum(),missing=(use<0).sum())

def panels(folder,d):
    t=lists(tables(folder))
    for key,f in dict(extended=t['both'],**pick(folder)).items():
        ids=f.index.intersection(d.index)
        ids=ids[d.loc[ids,'main']]
        ref=f.loc[ids]
        yield key,pd.Series(np.sign(ref.beta),index=ref.index)

def ratio_scale(a):
    eligible=(a>0).all(1)
    ratios=a[eligible]/np.exp(np.log(a[eligible]).mean(1))[:,None]
    sf=np.median(ratios,axis=0)
    return sf/np.exp(np.log(sf).mean()),eligible.sum()

def versions(a):
    sf,k=ratio_scale(a)
    yield 'normalized_plus1',np.log2(a/sf+1),k
    for c in [.1,.5,1]:
        yield 'cpm_plus'+str(c),np.log2(a/a.sum(0)*1e6+c),len(a)
    ok=np.median(a,axis=1)>=10
    x=np.log2(a+1)
    yield 'centered_log',x-np.median(x[ok]-x[ok].mean(1)[:,None],axis=0),ok.sum()

def contrast(z):
    assert z.shape==(4,)
    p=z[:2];c=z[2:]
    dif=(p[:,None]-c[None,:]).ravel()
    return dict(log2diff=p.mean()-c.mean(),ratio=2**(p.mean()-c.mean()),
          min_log2=dif.min(),max_log2=dif.max(),up=(dif>1.e-12).sum(),down=(dif< -1.e-12).sum())

def first_pass(folder,source,cache,out):
    d,x,y,ii=common(cache)
    panels0=dict(panels(source,d))
    df,meta,e=isogenic(folder)
    loc,status=common_map(d,df)
    hit=loc>=0
    a0=df.to_numpy()
    qi=[];runs=[];gene=[];panel=[];maps=[];all_effects=[]
    for arm,a in zip(['SBMA','SCA1'],[a0[:,:4],a0[:,4:]]):
        cpm=a/a.sum(0)*1.e6
        sf,k=ratio_scale(a)
        mincorr=np.corrcoef(np.log2(cpm+.5).T)[np.triu_indices(4,1)].min()
        runs.append(dict(arm=arm,rows=len(a),samples=a.shape[1],lines=1,run_count=len(e)//2,
                    all_positive=k,nonzero_min=(a>0).sum(0).min(),nonzero_max=(a>0).sum(0).max(),
                    library_min=a.sum(0).min(),library_max=a.sum(0).max(),factor_min=sf.min(),
                    factor_max=sf.max(),min_correlation=mincorr,**status))
        for version,logged,size in versions(a):
            head=dict(arm=arm,scale=version)
            mapped=np.full((len(d),4),np.nan)
            mapped[hit]=logged[loc[hit]]
            changes=mapped[:,:2].mean(1)-mapped[:,2:].mean(1)
            targets={}
            for symbol in dict.fromkeys(PR+sum(CONTEXT.values(),[])):
                wh=np.flatnonzero(d.key==symbol)
                idx=loc[wh[0]] if len(wh) else df.index.get_indexer([symbol])[0]
                targets[symbol]=idx
                row=dict(**head,gene=symbol,available=idx>=0)
                if idx>=0:
                    row.update(source_row=df.index[idx],disease_count_mean=a[idx,:2].mean(),
                               corrected_count_mean=a[idx,2:].mean(),minimum_count=a[idx].min(),
                               disease_cpm=cpm[idx,:2].mean(),corrected_cpm=cpm[idx,2:].mean(),
                               **contrast(logged[idx]))
                gene.append(row)
            for name,g in CONTEXT.items():
                idx=[targets[s] for s in g if targets[s]>=0]
                use=np.array(idx,dtype=int)
                assert len(set(idx))==len(idx)
                panel.append(dict(**head,panel=name,n_reference=len(g),available=len(idx),
                             type='mean',nonzero_any=(a[use].max(1)>0).sum(),ten_all=(a[use].min(1)>=10).sum(),
                             **(contrast(logged[use].mean(0)) if len(idx) else {})))
            for name,r in panels0.items():
                idx=d.index.get_indexer(r.index)
                idx=idx[hit[idx]]
                w=r.loc[d.index[idx]].to_numpy()
                q=mapped[idx]
                n=(w>0).sum()
                if n==0 or n==len(w):continue
                effect=q[w>0].mean(0)-q[w<0].mean(0)
                table=dict(**head,panel=name,n_reference=len(r),available=len(idx),
                           type='positive_minus_negative',n_positive=n,n_negative=len(w)-n,
                           nonzero_any=(a[loc[idx]].max(1)>0).sum(),ten_all=(a[loc[idx]].min(1)>=10).sum(),
                           same=(changes[idx]*w>0).sum(),opposite=(changes[idx]*w<0).sum(),
                           same_all_pairs=((q[:,:2,None]-q[:,None,2:])*w[:,None,None]>0).all((1,2)).sum(),
                           **contrast(effect))
                panel.append(table)
                if name=='agree72' and version=='normalized_plus1':
                    for i,s in zip(idx,w):
                        all_effects.append(dict(arm=arm,symbol=d.key.iloc[i],stable_id=d.index[i],
                             expected=s,mean_count=a[loc[i]].mean(),**contrast(mapped[i])))
    save(out,'isogenic_qc',runs)
    save(out,'isogenic_targets',gene)
    save(out,'isogenic_panels',panel)
    save(out,'isogenic_shared',all_effects)

if __name__=='__main__':
    folder,source,cache,out=sys.argv[1:]
    first_pass(folder,source,cache,out)
