"""P60b-d. Audit common controls. Analyse the four exposures once.
Control-sharing can induce cross-arm correlations even for independent shifts.
"""
from challenge import *
from scipy.stats import pearsonr,spearmanr
from itertools import combinations
from gzip import decompress
from hashlib import sha256
ARMS=['CON','IL6','LIF','OSM','EDA']
EXTRA='Cxcl10 Cxcl9 Cxcl11 Il6 Serpina3n Serpinb2 Ampd3 Mt1 Mt2 Igfbp3 Cebpd Stat3 Stat1 Ccl2 Ccl5 Isg15 Ddit4'.split()
CYT={
 'GSE222208.txt':('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE222208&targ=gsm&form=text&view=quick',
                  'ec9e220ee84df66e5e7dbb258ab83ac8e019e2030e281ae4d86cc82a1e59d47b'),
 'GSE222208_RAW.tar':('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE222nnn/GSE222208/suppl/GSE222208_RAW.tar',
                      '70922c3df187b7eb0ec3fb0a34afd4ff9c514162a446407127298cdd6a41022f')}


def join(path,out=None):
    r=[];files={};columns=[]
    for tag,g in [('GSE222208',ARMS[:4]),('GSE245799',['CON','EDA'])]:
        txt=(path/(tag+'.txt')).read_text()
        records=re.findall(r'\^SAMPLE = (GSM\d+)\n(.*?)(?=\^SAMPLE|\Z)',txt,flags=re.S|re.M)
        assert len(records)==2*len(g)
        with tarfile.open(path/(tag+'_RAW.tar')) as t:
            assert len(t.getnames())==len(records)
            for i,(gsm,meta) in enumerate(records):
                arm=g[i//2];lib=arm+'_'+str(1+i%2)
                srx=re.findall('term=(SRX[0-9]+)',meta)
                assert len(srx)==1
                label={'CON':'Control','EDA':'EDA-A2'}.get(arm,arm)
                hours=48 if tag.endswith('208') else 24
                name=gsm+'_'+lib+'_HTSeq.txt.gz'
                assert '/'+name+'\n' in meta and 'treatment: '+label+'\n' in meta
                assert str(hours)+'hrs' in meta.split('!Sample_title = ')[1].splitlines()[0]
                assert 'harvested 72hrs after differentiation' in meta
                payload=decompress(t.extractfile(name).read())
                sig=sha256(payload).hexdigest()
                r.append((tag,gsm,srx[0],hours,lib,sig,len(payload)))
                if lib in files:
                    assert arm=='CON' and files[lib]==payload
                    continue
                files[lib]=payload
                with gzip.GzipFile(fileobj=t.extractfile(name)) as h:
                    col=pd.read_table(h,names=['gene',lib],index_col=0)[lib]
                columns.append(col)
    z=pd.concat(columns,axis=1)
    assert z.index.is_unique and z.shape==(53652,10) and z.notna().all().all()
    z=z[z.index.str.startswith('ENSMUSG')]
    assert len(z)==53647
    assert np.array_equal(z[['CON_1','CON_2','EDA_1','EDA_2']].values,counts(path).values)
    a=pd.DataFrame(r,columns=['study','sample','experiment','hours','library','sha256','bytes'])
    assert a.sha256.nunique()==10 and len(a)==12
    if out is not None:a.to_csv(out/'count_audit.csv',index=False)
    return z,a


def library_y(z,cache,how='cpm'):
    if how=='cpm':y=np.log2(cpm(z)+.5)
    elif how=='median':y=np.log2(z.div(log_factors(z),axis=1)+1)
    else:raise ValueError(how)
    names=mapping(cache).symbol.reindex(z.index)
    return as_symbol(y,names),as_symbol(cpm(z),names)


def contrasts(y):
    tag=y.columns.str.split('_').str[0]
    means=y.T.groupby(tag,sort=False).mean().T
    assert list(means)==ARMS
    return means[ARMS[1:]].sub(means.CON,axis=0)


def coefficients(y,z,name):
    return dict(contrast=name,pearson=pearsonr(y,z).statistic,
                spearman=spearmanr(y,z).statistic,
                covariance=np.cov(y,z)[0,1],n=len(y))


def agreement(y,norm,how,out):
    designs=[];covs=[]
    for limit in [1,5,20]:
        x=y[norm.mean(axis=1)>=limit]
        for left,right in combinations(ARMS[1:],2):
            l,r=(x.filter(regex='^'+k+'_').mean(axis=1) for k in [left,right])
            c1=x.CON_1;c2=x.CON_2
            c=(c1+c2)*.5
            tests={'shared':(l-c,r-c),'split12':(l-c1,r-c2),'split21':(l-c2,r-c1),
                   'both1':(l-c1,r-c1),'both2':(l-c2,r-c2)}
            values={k:coefficients(*ab,k) for k,ab in tests.items()}
            # Split baselines cancel the shared-control variance estimate
            # in the covariance, but not in the rank correlation.
            var=np.var(c1-c2,ddof=1)/4
            cov=values['shared']['covariance']
            split=(values['split12']['covariance']+values['split21']['covariance'])/2
            assert abs(cov-var-split)<1e-10
            for item in values.values():
                designs.append(dict(method=how,threshold=limit,A=left,B=right,
                                    common_term=var,net_cov=split,**item))
            va=np.var(l-c,ddof=1);vb=np.var(r-c,ddof=1)
            covs.append(dict(method=how,threshold=limit,A=left,B=right,n=len(x),
                shared=cov,common_term=var,split=split,sd_A=va**.5,sd_B=vb**.5,
                raw=cov/(va*vb)**.5,
                split_min=min(values['split12']['pearson'],values['split21']['pearson']),
                split_max=max(values['split12']['pearson'],values['split21']['pearson'])))
    pd.DataFrame(designs).to_csv(out/(how+'_all.csv'),index=False,float_format='%.9g')
    pd.DataFrame(covs).to_csv(out/(how+'_cov.csv'),index=False,float_format='%.9g')
    return pd.DataFrame(covs)


def report(path,cache,out):
    out.mkdir(parents=True,exist_ok=True)
    z,a=join(path,out)
    print('entries vs distinct',len(a),a.sha256.nunique())
    for how in ['cpm','median']:
        y,n=library_y(z,cache,how)
        d=contrasts(y)
        focus=SENTINELS+EXTRA+HELD
        t=d.reindex(focus)
        for other in ARMS[1:4]:
            t['EDA_minus_'+other]=t.EDA-t[other]
            val=y.filter(regex='^EDA_').min(axis=1)-y.filter(regex='^'+other+'_').max(axis=1)
            t['smallest_'+other]=val.reindex(t.index)
        t['base_cpm']=n.filter(regex='^CON_').mean(axis=1)
        t.to_csv(out/(how+'_panel.csv'),index_label='gene',float_format='%.9g')
        sel='Eda2r Map3k14 Nfkb2 Relb Eda Mymx Cxcl10 Fbxo32 Trim63 Sln Uchl1 Ankrd1 Osmr Tnfrsf12a Tnfaip3 Traf3 Nfkbia'.split()
        print(how,t.loc[sel,ARMS[1:]+['base_cpm']].round(3).to_string())
        u=agreement(y,n,how,out)
        print(u.loc[u.threshold==5].round(4).to_string(index=False))


if __name__=='__main__':
    path,cache,out=map(Path,sys.argv[1:4])
    check(path,{**INPUT,**CYT},'--fetch' in sys.argv)
    report(path,cache,out)
