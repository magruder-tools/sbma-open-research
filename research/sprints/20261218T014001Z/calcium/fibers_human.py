"""P61t,u. Pair MHC pools within person and time, not by library order.
Analyze public bulk data separately. Only summaries leave the analysis.
"""
from pathlib import Path
import re,sys
import numpy as np
import pandas as pd
from scipy import stats
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'ligand'))
from challenge import check,log_factors
import acquire
FILES={
  "GSE130977.txt": [
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE130977&targ=gsm&form=text&view=quick",
    "5e363eeacb69d4d4947130fbd279ffa9b4750497d7d96dbbbcb8af9723d5a83b"
  ],
  "GSE235781.txt": [
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE235781&targ=gsm&form=text&view=quick",
    "d9136f110d753892bd132e5c0b02ba81c289c9ab5517b1daca35b1dcb332d51c"
  ],
  "GSE236600.txt": [
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE236600&targ=gsm&form=text&view=quick",
    "c670b4aa14ded8690e634cbd268227cfeec27b64305ddeee4a7e9f3a65863b40"
  ],
  "GSE200398.txt": [
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE200398&targ=gsm&form=text&view=quick",
    "c4e81f76c9977cb998ca2b4344c11d76455f8d61ff9b95482326e5de3ae66e09"
  ],
  "GSE130977_OHM_pre_featureCounts.txt.gz": [
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE130nnn/GSE130977/suppl/GSE130977_OHM_pre_featureCounts.txt.gz",
    "ff6575f68bb35bc6178c143fefef34dabe5e8a85454a4a06fe42453f771abe2e"
  ],
  "GSE235781_counts_geo.txt.gz": [
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE235nnn/GSE235781/suppl/GSE235781_counts_geo.txt.gz",
    "1d0f08a9640954425a853a456f9384f5f0b865dac52527316b02d73596273c3a"
  ],
  "GSE200398_Kallisto_raw_counts.csv.gz": [
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE200nnn/GSE200398/suppl/GSE200398_Kallisto_raw_counts.csv.gz",
    "c07193cfe22da55f1d6951c2f935df710c5a4bbb1adff6df71487781bd8f1caf"
  ]
}

GENES=('SLN ATP2A1 ATP2A2 CANX PLN CASQ1 CASQ2 PVALB RYR1 MYH7 MYH2 MYH1 '
       'TNNI1 TNNI2 TNNC1 TNNC2 ACTA1 TTN CKM GAPDH PPIA TBP RPLP0').split()


def readmeta(d,g):
    t=(d/f'GSE{g}.txt').read_text()
    records={}
    for b in t.split('^SAMPLE = ')[1:]:
        k=b.splitlines()[0].strip()
        assert k not in records
        fields=dict(re.findall(r'!Sample_characteristics_ch1 = ([^:]+): (.+)',b))
        desc=re.findall(r'!Sample_description = (.+)',b)[0]
        if g==200398:
            records[k]=[desc,float(fields['percent of fast fibers']),float(fields['age'])]
            continue
        if g==130977 or (g==236600 and 'subjectid' in fields):
            grp,time,num='OH','PRE',fields['subjectid']
            fiber={'Type I':'SLOW','Type IIa':'FAST'}[fields['fiber-type']]
            assert fields['time.point']=='basal' and fields['training.state']=='untrained'
            desc='Sample_OHM_'+re.search(r'!Sample_title = (\S+)',b)[1]+'_sequence.fastqAligned.sortedByCoord.out.bam'
        else:
            grp,time,num,fiber=[fields[q]for q in ('age.group','time.point','subject.id','fiber-type')]
            desc=desc.replace('_OH_','_OHM_').replace('_YE_','_YEM_')
        pos={('SLOW','PRE'):'A',('FAST','PRE'):'C',('SLOW','POST'):'B',('FAST','POST'):'D'}
        pref=grp+('M'if grp!='LLE' else '')
        assert desc.startswith(f'Sample_{pref}_{num}{pos[fiber,time]}_')
        records[k]=[desc,grp,time,num,fiber]
    return records


def data(d,g):
    f=next(d/v for v in FILES if v.startswith(f'GSE{g}_'))
    z=pd.read_csv(f,sep=',' if g==200398 else r'\s+',index_col=0)
    if g!=200398:z=z.iloc[:,5:]
    z=z[z.index.str.startswith('ENSG')].astype(float)
    assert np.isfinite(z.values).all() and z.values.min()>=0
    z.index=z.index.str.split('.').str[0]
    meta=readmeta(d,g)
    cols=['file','fast','age']if g==200398 else ['file','grp','time','num','fiber']
    m=pd.DataFrame(list(meta.values()),columns=cols).set_index('file')
    assert z.columns.is_unique and m.index.is_unique and set(z.columns)==set(m.index)
    return z,m.loc[z.columns].rename_axis('file')


def names(cache):
    f=acquire.get('hum',cache)
    a=pd.read_table(f,usecols=['gene_id','external_gene_name'])
    q=a.loc[a.external_gene_name.isin(GENES)].set_index('gene_id').external_gene_name
    assert q.is_unique and q.index.is_unique and set(q)==set(GENES)
    assert q['ENSG00000196296']=='ATP2A1' and q['ENSG00000127022']=='CANX'
    assert q['ENSG00000170290']=='SLN' and q['ENSG00000174437']=='ATP2A2'
    return q


def normalized(z,a):
    raw=z.loc[a.index].rename(index=a.to_dict())
    assert raw.index.is_unique
    lib=1e6/z.sum()
    cpm=raw.mul(lib)
    sf=log_factors(z)
    out={'CPM':cpm,'median':raw.div(sf)*1e6/(z.sum()/sf).median(),
         'counts':raw}
    return out


def samples(d,cache):
    a=names(cache)
    ma,mb=readmeta(d,130977),readmeta(d,235781)
    assert len(ma)==18 and len(mb)==81 and set(ma).isdisjoint(mb)
    assert {**ma,**mb}==readmeta(d,236600)
    za,x=data(d,130977)
    zb,y=data(d,235781)
    assert za.index.equals(zb.index)
    m=pd.concat([x,y],axis=0)
    z=pd.concat([za,zb],axis=1)
    assert not m.duplicated().any()
    for g in ['OH','LLE','YE']:
        ms=m.loc[m.grp==g]
        assert len(set(ms.num))=={'OH':9,'LLE':8,'YE':8}[g]
    yield normalized(z,a),m
    z,m=data(d,200398)
    assert len(m)==24 and (m.fast.between(0,100)).all()
    yield normalized(z,a),m


def measures(norm):
    for how,linear in norm.items():
        for pc in ([0,.05,.5,1] if how=='CPM' else [0,.5]):
            y=np.log2((linear+pc).where(linear+pc>0))
            for num,den in [('SLN','ATP2A1'),('SLN','ATP2A2'),('SLN','CANX'),
                            ('ATP2A1','CANX'),('ATP2A2','CANX'),('SLN','TTN'),
                            ('SLN','ACTA1'),('SLN','PLN'),('MYH2','MYH7')]:
                y.loc[num+'/'+den]=y.loc[num]-y.loc[den]
            pump=linear.loc['ATP2A1']+linear.loc['ATP2A2']+pc
            y.loc['SLN/sum']=y.loc['SLN']-np.log2(pump.where(pump>0))
            yield how,pc,y


def matched(m):
    for time,n in [('PRE',24),('POST',25)]:
        idx=m[m.time==time].reset_index().pivot(index=['grp','num'],columns='fiber',values='file')
        assert idx.shape==(25,2) and len(idx.dropna())==n
        idx=idx.dropna()
        for key,grps in [('all',['OH','LLE','YE']),('trained',['LLE','YE'])]+[(g,[g])for g in ['OH','LLE','YE']]:
            current=idx[idx.index.get_level_values('grp').isin(grps)]
            yield time,key,current.SLOW,current.FAST


def paired(norm,m,out):
    rows=[]
    levels=[]
    for time,key,s,f in matched(m):
        for g in GENES:
            for fiber,cols in [('I',s),('IIa',f)]:
                z=norm['counts'].loc[g,cols]
                levels.append([time,key,fiber,g,len(z),sum(z>0),z.median(),norm['CPM'].loc[g,cols].median()])
    for how,pc,y in measures(norm):
        for time,key,s,f in matched(m):
            for g,v in y.iterrows():
                a=v[f].to_numpy();b=v[s].to_numpy()
                delta=a-b
                if np.any(~np.isfinite(delta)):continue
                n=len(a)
                pos=sum(delta>0);nonzero=sum(delta!=0)
                p=stats.binomtest(pos,nonzero).pvalue if nonzero else 1
                half=stats.t.ppf(.975,n-1)*stats.sem(delta)
                rows.append([time,key,how,pc,g,n,b.mean(),a.mean(),delta.mean(),np.median(delta),
                             delta.mean()-half,delta.mean()+half,pos,nonzero,p])
    pd.DataFrame(rows,columns='time group method pc marker n slow fast delta median lo hi positive nonzero pSign'.split()).to_csv(
        out/'paired.csv',index=False,float_format='%.10g')
    pd.DataFrame(levels,columns='time group fiber marker n nonzero countsMed cpmMed'.split()).to_csv(
        out/'levels.csv',index=False,float_format='%.10g')


def tissue(norm,m,out):
    def ranks(y):return stats.rankdata(y,axis=-1)
    def r(x,y):
        a=x-x.mean(axis=-1,keepdims=True);b=y-y.mean(axis=-1,keepdims=True)
        return (a*b).sum(axis=-1)/np.sqrt((a*a).sum(axis=-1)*(b*b).sum(axis=-1))
    rows=[]
    age=ranks(m.age)
    z=np.array([np.ones(len(m)),age]).T
    rem=np.eye(len(m))-z @ np.linalg.pinv(z)
    u=ranks(m.fast)
    for how,pc,y in measures(norm):
        y=y.dropna()
        v=ranks(y.values)
        rho=r(v,u)
        partial=r(v @ rem,u @ rem)
        loo=np.array([r(ranks(np.delete(y.values,i,axis=1)),ranks(np.delete(m.fast.values,i)))for i in range(len(m))])
        for j,g in enumerate(y.index):
            rows.append([how,pc,g,len(m),rho[j],partial[j],loo[:,j].min(),loo[:,j].max()])
    pd.DataFrame(rows,columns='method pc marker n rho agePartial dropMin dropMax'.split()).to_csv(
        out/'bulk.csv',index=False,float_format='%.10g')


def subsets(norm,m):
    from itertools import combinations,batched
    assert len(m)==24
    z=norm['CPM']
    markers={'SLN':z.loc['SLN'],'ATP2A1':z.loc['ATP2A1'],'ATP2A2':z.loc['ATP2A2'],
             'SLN/ATP2A1':(z.loc['SLN']+.5)/(z.loc['ATP2A1']+.5)}
    vals=np.array([m.fast,*markers.values()])
    rows=[]
    for n in [23,21,18]:
        total=0;minima=np.ones(len(markers));maxima=-minima
        for chunk in batched(combinations(range(len(m)),n),2048):
            total+=len(chunk)
            v=stats.rankdata(vals[:,np.asarray(chunk)],axis=2)
            v=v-v.mean(axis=2,keepdims=True)
            v=v/np.linalg.norm(v,axis=2,keepdims=True)
            rho=(v[:1]*v[1:]).sum(axis=2)
            minima=np.minimum(minima,rho.min(axis=1))
            maxima=np.maximum(maxima,rho.max(axis=1))
        rows.extend([n,total,key,lo,hi] for key,lo,hi in zip(markers,minima,maxima))
    return pd.DataFrame(rows,columns=['k','combinations','marker','rho_min','rho_max'])


if __name__=='__main__':
    d,c,out=map(Path,sys.argv[1:4])
    out.mkdir(exist_ok=True,parents=True)
    check(d,FILES,'--fetch' in sys.argv)
    acquire.check([row for row in acquire.manifest()if row['key']=='hum'],c)
    a,b=samples(d,c)
    paired(*a,out)
    tissue(*b,out)
    subsets(*b).to_csv(out/'subsets.csv',index=False,float_format='%.10g')
