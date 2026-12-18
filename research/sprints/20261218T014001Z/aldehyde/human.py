"""P57e. Human disease comparisons using deposited normalized array signal
or gene-level RNA counts. Rows summarized by group, no individual output.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import re,gzip,hashlib,io,tarfile,sys
from itertools import combinations
from scipy import stats
H={41414:'ec924394599a63e208edcb14259aba8943d18630e8ccc0855707868cda95f3ec',
   26276:'e258152587680caa593280d228c1f19a3af5ac6b23f465f32367b1c4985d204e',
   122261:'b4493e9fcfe195cff739cfad2646b2eaf51e3970ab0c6200579574e4220603b8',
   215364:'bb52f5cd4fe4827af1d31a616dabb2779d0ef895fde80642be065f3d9db41169'}
PROBE={41414:'205623_at',26276:'8013384',122261:'3748957'}
TARGET=('ALDH3A1 ANKRD1 MYOG NCAM1 CHRNG RUNX1 ALDH1A1 ALDH2 HMOX1 NQO1 GCLM '
        'MYMK MYH1 MYH2 MYH7 CKM ACTA1 TTN MB CA3 TNNI1 GAPDH TBP RPLP0').split()


def sym(k,p):
    v=p[10] if k==41414 else p[9]
    s=v.split(' /// ')
    if k==41414:names=set(s)
    else:names=set(q.split(' // ')[1]for q in s if ' // ' in q)
    valid=names.intersection(TARGET)
    return next(iter(valid)) if len(valid)==1 else None


def array(folder,k):
    raw=gzip.open(folder/f'GSE{k}.txt.gz','rb').read()
    assert hashlib.sha256(raw).hexdigest()==H[k]
    samples=raw.decode('utf-8',errors='replace').replace('\r','').split('^SAMPLE = ')
    platform=samples[0].split('!platform_table_begin\n')[1].split('!platform_table_end')[0].splitlines()
    ann={}
    for line in platform[1:]:
        p=line.split('\t')
        if len(p)<11:continue
        g=sym(k,p)
        if g:ann[p[0]]=g
    assert [j for j,g in ann.items()if g=='ALDH3A1']==[PROBE[k]]
    series=[];labels=[];site=[]
    for s in samples[1:]:
        head,data=s.split('!sample_table_begin\n')
        t=re.search('!Sample_title = (.*)',head)[1].lower()
        a='ALS' if 'als' in t else 'MMN' if 'mmn' in t else 'control'
        term={41414:'disease status',26276:'disease state',122261:'pathology'}[k]
        check=re.search('!Sample_characteristics_ch1 = '+term+': (.*)',head)[1].lower().strip()
        assert a=={'als':'ALS','amyotrophic lateral sclerosis':'ALS','multifocal motor neuropathy':'MMN',
                   'healthy':'control','control':'control','none':'control'}[check]
        labels.append(a)
        site.append('deltoid' if 'tissue: deltoid' in head else 'other')
        d=data.split('!sample_table_end')[0]
        frame=pd.read_csv(io.StringIO(d),sep='\t',dtype={'ID_REF':str}).set_index('ID_REF')
        assert frame.index.is_unique
        series.append(frame.VALUE)
    x=pd.concat(series,axis=1)
    x.columns=range(x.shape[1])
    assert len(samples)-1=={122261:12,26276:9,41414:14}[k]
    rows=[p for p in ann if p in x.index]
    assert PROBE[k]in rows
    val=x.loc[rows].copy()
    assert np.isfinite(val).all().all()
    val.index=[ann[p]for p in rows]
    # Mean over annotated probe sets, on deposited scale.
    out=val.groupby(level=0).mean()
    ranks=100*x.rank(pct=True).loc[PROBE[k]]
    return out,np.array(labels),np.array(site),ranks.values


def rna(folder,mapfile):
    f=folder/'GSE215364_RAW.tar'
    assert hashlib.sha256(f.read_bytes()).hexdigest()==H[215364]
    ref=pd.read_csv(mapfile,sep='\t',usecols=['gene_id','external_gene_name']).set_index('gene_id').external_gene_name
    assert ref['ENSG00000108602']=='ALDH3A1'
    frame=[];lab=[]
    with tarfile.open(f)as u:
        for h in u:
            if not h.name.endswith('geneCOUNT.txt.gz'):continue
            assert ('_NORMAL_' in h.name)!=('_ALS_' in h.name)
            lab.append('ALS' if '_ALS_' in h.name else 'control')
            v=pd.read_csv(u.extractfile(h),compression='gzip',sep='\t',index_col=0)
            assert v.shape[1]==1
            frame.append(v.iloc[:,0])
    c=pd.concat(frame,axis=1)
    c=c.loc[c.index.str.startswith('ENSG')]
    assert len(lab)==10 and np.isfinite(c).all().all()
    c=c.astype(float)
    z=c/c.sum()*1e6
    raw=c.loc['ENSG00000108602'].values
    print('Gene totals, control and ALS',[(k,int(raw[np.array(lab)==k].sum()))for k in ['control','ALS']])
    names=ref.reindex(c.index)
    ok=names.isin(TARGET)&~names.duplicated(False)
    y=z[ok].copy()
    y.index=names[ok].values
    return y,np.array(lab),100*z.rank(pct=True).loc['ENSG00000108602'].values


def compare(X,g,case,ref):
    i,j=g==case,g==ref
    a,b=X.loc[:,i].values,X.loc[:,j].values
    n,m=i.sum(),j.sum()
    x=np.column_stack([a,b])
    idx=np.array(list(combinations(range(n+m),n)))
    possible=x[:,idx].sum(axis=2)
    dif=possible/n-(x.sum(axis=1,keepdims=True)-possible)/m
    delta=a.mean(axis=1)-b.mean(axis=1)
    assert np.allclose(delta,dif[:,0])
    p=(abs(dif)>=abs(delta[:,None])-1e-9).mean(axis=1)
    omit=np.concatenate([(a.sum(axis=1)[:,None]-a)/(n-1)-b.mean(axis=1)[:,None],
                    a.mean(axis=1)[:,None]-(b.sum(axis=1)[:,None]-b)/(m-1)],axis=1)
    return pd.DataFrame(dict(name=X.index,n=n,m=m,mean1=a.mean(axis=1),mean0=b.mean(axis=1),
        delta=delta,median_diff=np.median(a,axis=1)-np.median(b,axis=1),p=p,
        min_del=omit.min(axis=1),max_del=omit.max(axis=1)))


def main(folder,mapping,out):
    results=[]
    def add(k,assay,v,g,ranks,expos,ref):
        x=compare(v,g,expos,ref)
        results.append(x.assign(GSE=k,model=assay,sample=expos,ref=ref))
        if assay not in ['RNA+.1','RNA+1']:
            r=x[x.name.isin(['ALDH3A1','ANKRD1','MYOG','CHRNG'])]
            print(k,assay,expos,ref,len(x),'ALDH3A1 reference percentile',round(np.median(ranks[g==ref]),1))
            print(r[['name','n','m','mean1','mean0','delta','p','min_del','max_del']].round(3).to_string(index=False))
    for k in PROBE:
        v,g,sites,ranks=array(folder,k)
        add(k,'array',v,g,ranks,'ALS','control')
        if k==26276:
            add(k,'array',v,g,ranks,'MMN','control')
            add(k,'array',v,g,ranks,'ALS','MMN')
        if k==41414:
            m=sites=='deltoid'
            add(k,'deltoid',v.loc[:,m],g[m],ranks[m],'ALS','control')
    z,g,ranks=rna(folder,mapping)
    for epsilon in [.5,.1,1]:
        add(215364,'RNA+'+str(epsilon).lstrip('0'),np.log2(z+epsilon),g,ranks,'ALS','control')
    r=pd.concat(results)
    r.to_csv(out/'human.csv',index=False,float_format='%.9g')


if __name__=='__main__':main(*map(Path,sys.argv[1:]))
