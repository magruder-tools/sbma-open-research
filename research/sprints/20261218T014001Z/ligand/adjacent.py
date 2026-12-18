"""P60c/e. Independent comparators and paired mouse tissue from public data."""
from joint import *
import io
HASH={
 'GSE313229.txt':'276d2f2cf66af4307acdde4b24e987aeea783df2c86f49022ad7d73c07274f5e',
 'GSE313229_RAW.tar':'ae8bb4b2c1245966953a5073243ebc97b2ec08ebcbe2aeff7f3b11313b21cd31',
 'GSE309438.txt':'e3fe7c0e1fb29b719eaa89f38fe425324f007c679d1a5a107f3fc571e17ec97c',
 'GSE309438_raw_count.tsv.gz':'a1fa0eea267b815d4ae97e767787b42f873b34c78a1c5e43d4029ce2af819b30',
 'GSE268411.txt':'d0add60e5e5eeee754335d717265216a6dcc25fe5f4aa6db0febb041669acf38',
 'GSE268411_LAL19643_12h_T_vs_12h_UT_wFPKM.tsv.gz':'b2fa62bf7c0af698809e50dce921e9a836819cbba4833dc9e386aba9e75afff1',
 'GSE252533_linux_C2C12_fpkm.csv.gz':'25daeb7713d8410b991ff983e86e0e480887bb4935dacf8aed36c620c2b5b00f',
 'GSE252533.txt':'379a84db5e6af7872978ab2d62a1354f45eac86715f3669d7a683049e6f7fef3',
 'GSE100686_shEda_muscle_FPKM.xls.gz':'6781dd2d6f63c0dcb1f9edfe6fc1ce24880e7e58b71dcd5b1f05a519f2fa382e',
 'GSE100686.txt':'7e42f10bd61cedc0fa91ff64bde2f122fd3f7687a68a316a54c3e5a9873d986b'}


def sources():
    urls={}
    for f,h in HASH.items():
        code=f[:9]
        if f.endswith('.txt'):
            url='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+code+'&targ=gsm&form=text&view=quick'
        else:url='https://ftp.ncbi.nlm.nih.gov/geo/series/'+code[:-3]+'nnn/'+code+'/suppl/'+f
        urls[f]=(url,h)
    return urls


def normalize_alias(y):
    y=y.copy()
    for key,target in [('Gm7325','Mymx'),('Tmem8c','Mymk')]:
        if key in y.index and target not in y.index:y=y.rename(index={key:target})
    assert y.index.is_unique
    return y


def feeding(path):
    txt=(path/'GSE313229.txt').read_text()
    records=re.findall(r'\^SAMPLE = (GSM\d+)\n(.*?)(?=\^SAMPLE|\Z)',txt,flags=re.S|re.M)
    data=[];groups=[]
    assert len(records)==16
    with tarfile.open(path/'GSE313229_RAW.tar') as t:
        assert len(t.getnames())==16
        for i,(gsm,meta) in enumerate(records):
            v=re.search(r'!Sample_title = TA, (Ad Libitum|Intermittent Fasting), (Saline|CTX), rep([1-4])',meta)
            diet,vessel,rep=v.groups()
            assert 'contralateral leg' in meta and '5 days' in meta
            name=next(k for k in t.getnames() if k.startswith(gsm+'_'))
            assert '/'+name+'\n' in meta
            mouse,side=re.search(r'_(\d+)([LR])_HTSeq',name).groups()
            assert (side=='R')==(vessel=='CTX')
            group=['IF' if diet.startswith('Inter') else 'AL',vessel,mouse,rep]
            groups.append(group)
            with gzip.GzipFile(fileobj=t.extractfile(name)) as h:
                col=pd.read_table(h,names=['gene',gsm],index_col=0)[gsm]
            data.append(col)
    z=pd.concat(data,axis=1)
    s=pd.DataFrame(groups,columns=['diet','side','mouse','rep'],index=z.columns)
    assert (s.groupby('mouse').diet.nunique()==1).all() and (s.groupby('mouse').side.nunique()==2).all()
    assert (s.groupby('mouse').rep.nunique()==1).all() and (s.groupby(['diet','rep']).mouse.nunique()==1).all()
    assert z.index.is_unique and z.notna().all().all()
    z=z[z.index.str.startswith('ENSMUSG')]
    assert len(s.mouse.unique())==8
    return z,s


def factorial(y,s):
    a=s.sort_values(['diet','rep'])
    x=y[a.index]
    mask=a.side.eq('CTX')
    left=x.loc[:,~mask];right=x.loc[:,mask]
    assert a[mask].mouse.to_list()==a[~mask].mouse.to_list()
    left.columns=a.loc[~mask,'mouse'];right.columns=a.loc[mask,'mouse']
    injury=right-left
    fast=a.loc[mask,'diet'].eq('IF').values
    for name,q in [('saline',left),('CTX',right),('response',injury)]:
        yield 'fasting_'+name,q,fast,False,False,'log2CPM' if name!='response' else 'interaction'
    for name,use in [('IF',fast),('AL',~fast)]:
        c=x[a[a.diet.eq(name)].index]
        yield 'injury_'+name,c,mask.loc[c.columns].values,True,False,'log2CPM'


def additional(path,cache):
    m=mapping(cache)
    # TWEAK treatments correspond to trials in the six source records.
    text=(path/'GSE268411.txt').read_text()
    titles=re.findall(r'!Sample_title = C2C12, (untreated|treated), 12h, trial (\d)',text)
    assert titles==[(k,str(i)) for i in range(1,4) for k in ['treated','untreated']]
    assert text.count('treatment: 10ng/ml TWEAK')==3
    t=pd.read_table(path/'GSE268411_LAL19643_12h_T_vs_12h_UT_wFPKM.tsv.gz',index_col=0)
    sel=[f'T{j}_12h_{a}' for a in ('T','UT') for j in range(1,4)]
    x=as_symbol(t[sel],t.GeneName)
    assert x.min().min()>=0
    y=np.log2(x+.5)
    fc=as_symbol(t[['log2FoldChange']],t.GeneName).iloc[:,0]
    contrast=y.iloc[:,:3].mean(axis=1)-y.iloc[:,3:].mean(axis=1)
    ok=(x.mean(axis=1)>5)&fc.notna()
    rho=spearmanr(fc[ok],contrast[ok]).statistic
    print('TWEAK direction check',ok.sum(),rho)
    assert rho>.8
    yield 'TWEAK12',y,np.array([1,1,1,0,0,0],bool),True,False,'log2FPKM'
    z=pd.read_table(path/'GSE309438_raw_count.tsv.gz',index_col=0)
    assert list(z.columns)==['OITem_'+t+'_'+str(j) for t in ['Cont','TNF'] for j in range(1,4)]
    s=(path/'GSE309438.txt').read_text()
    assert s.count('biol rep')>=6 and s.count('treatment: TNF-α 100 ng/mL for 72 h')==3
    assert z.index.is_unique
    yield 'TNF72',np.log2(cpm(z)+.5),z.columns.str.contains('TNF'),False,False,'log2CPM'
    q=pd.read_csv(path/'GSE252533_linux_C2C12_fpkm.csv.gz',index_col=0)
    assert list(q.columns)==['AR'+j+'Q_0'+str(i) for j in ['24','97'] for i in range(1,5)]
    assert (path/'GSE252533.txt').read_text().count('!Sample_source_name_ch1 = C2C12 cell')==8
    yield 'C2C12_97Q',as_symbol(np.log2(q+.5),m.symbol.reindex(q.index)),q.columns.str.startswith('AR97'),False,False,'log2FPKM'
    q=pd.read_excel(io.BytesIO(gzip.decompress((path/'GSE100686_shEda_muscle_FPKM.xls.gz').read_bytes())),index_col=0)
    assert list(q.columns)==[s+str(j) for j in range(1,5) for s in ['Scr','sh']]
    assert (path/'GSE100686.txt').read_text().count('aav/knockdown: shEda')==4
    yield 'soleus_shEda',as_symbol(np.log2(q+.5),m.symbol.reindex(q.index)),q.columns.str.startswith('sh'),False,False,'log2FPKM'
    z,s=feeding(path)
    y=as_symbol(np.log2(cpm(z)+.5),m.symbol.reindex(z.index))
    yield from factorial(y,s)
    z,_=join(path)
    y,_=library_y(z,cache)
    for k in ['OSM','LIF','IL6']:
        u=y.loc[:,y.columns.str.startswith((k+'_','CON_'))]
        yield k+'48_shared',u,u.columns.str.startswith(k+'_'),False,False,'log2CPM'
        u=y.loc[:,y.columns.str.startswith((k+'_','EDA_'))]
        yield 'EDA_vs_'+k,u,u.columns.str.startswith('EDA_'),False,False,'log2CPM'


if __name__=='__main__':
    path,cache=map(Path,sys.argv[1:3])
    check(path,{**INPUT,**CYT,**sources()},'--fetch' in sys.argv)
    for name,y,t,*_ in additional(path,cache):
        assert y.index.is_unique and np.isfinite(y.values).all()
        print(name,y.shape,t.sum())
