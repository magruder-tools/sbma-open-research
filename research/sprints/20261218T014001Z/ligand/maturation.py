"""P60h. Are the broad sets markers of maturation or atrophy?"""
from fibers import summarize
from probe import *
PH={
  "GSE121590_whisker_processed_tpm.csv.gz": [
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE121nnn/GSE121590/suppl/GSE121590_whisker_processed_tpm.csv.gz",
    "b8bc8ab5d3a4da9d398c3f0f46e1a56abf8681da1a92ad25cd7b811626ed7227"
  ],
  "GSE121590.txt": [
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE121590&targ=gsm&form=text&view=quick",
    "750482ba09f7b0a0c0c2af5b99b5fe17fba7ec74866f2cb3068cad579fc1e68b"
  ],
  "GSE149606.txt": [
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE149606&targ=gsm&form=text&view=quick",
    "e97ebcc816ccf87c68409085dc0b634978f144e90719c0e68661d994c4ed7b48"
  ],
  "GSE149606_C2C12_mRNAseq_raw_counts.txt.gz": [
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE149nnn/GSE149606/suppl/GSE149606_C2C12_mRNAseq_raw_counts.txt.gz",
    "b2bef6a106a5507aec169edcff6a9df0f8f2d3cfd7dfc9cac2a3317995e6e736"
  ],
  "GSE149606_C2C12_mRNAseq_normalized_counts.txt.gz": [
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE149nnn/GSE149606/suppl/GSE149606_C2C12_mRNAseq_normalized_counts.txt.gz",
    "dbfcf3d58508013545071283699c8ddd903c04782ec6e77fd5999f63cec57a40"
  ],
  "GSE148667.txt": [
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE148667&targ=gsm&form=text&view=quick",
    "6aa47111f16d43e4de28346c74f463623e445ef6e3acd28f4fdf2077afd01383"
  ],
  "GSE148667_RAW.tar": [
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE148nnn/GSE148667/suppl/GSE148667_RAW.tar",
    "99c3ab40272fb59029f954500b2827a299dda9cff1dadb9e798d8cd6166ddb15"
  ],
  "GSE84158.txt": [
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84158&targ=gsm&form=text&view=quick",
    "19448ccd190da459f59d93e3c000845e7199828ea8095b0c93d97014db4b8e38"
  ],
  "GSE84158_gene_exp.diff.gz": [
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE84nnn/GSE84158/suppl/GSE84158_gene_exp.diff.gz",
    "5bf560ea612ec7cc448324158554968b765e7d40188a35f77b6c5d683a2b36d4"
  ],
  "Mus_musculus.GRCm38.cdna.all.fa.gz": [
    "https://ftp.ensembl.org/pub/release-102/fasta/mus_musculus/cdna/Mus_musculus.GRCm38.cdna.all.fa.gz",
    "2947b18c23ca387ca5509a298c8feaa09b719c0110852851892e973da60ff655"
  ]
}


def transcript_map(folder):
    d={}
    with gzip.open(folder/'Mus_musculus.GRCm38.cdna.all.fa.gz','rt') as f:
        for s in f:
            if not s.startswith('>'):continue
            a=s[1:].split('.')[0]
            b=s.split(' gene:')[1].split('.')[0]
            assert a.startswith('ENSMUST') and b.startswith('ENSMUSG') and a not in d
            d[a]=b
    return pd.Series(d)


def sum_gene(x,tx,mapping):
    x=x.copy()
    x.index=x.index.str.split('.').str[0]
    assert x.index.is_unique
    g=tx.reindex(x.index)
    w=x.groupby(g).sum()
    z=as_symbol(w,mapping.symbol.reindex(w.index))
    print('transcripts, mapped, genes, named genes',len(x),g.notna().sum(),len(w),len(z))
    print('retained TPM fraction',round((z.sum()/x.sum()).min(),4),round((z.sum()/x.sum()).max(),4))
    return z


def whisker(folder,tx,mapping):
    x=pd.read_csv(folder/'GSE121590_whisker_processed_tpm.csv.gz',index_col=0)
    info=(folder/'GSE121590.txt').read_text()
    titles=re.findall(r'!Sample_title = (\S+)',info)
    days=re.findall(r'day: ([137])\n',info)
    sides=re.findall(r'side: ([LR])\n',info)
    status=re.findall(r'lesioned: (Intact|Lesioned)\n',info)
    assert len(titles)==len(days)==len(sides)==len(status)==len(x.columns)==18
    note={}
    for a,b,c,d in zip(titles,days,sides,status):
        assert (c=='L')==(d=='Intact')
        tag=a.split('_')[-1]
        assert tag not in note
        note[tag]=b,c
    for i,j in enumerate(x.columns):
        tag=j.split('_')[-1]
        side='R' if i%2 else 'L'
        assert note[tag]==(j[0],side) and side in j and j.startswith('137'[i//6]+'-'+str(1+(i//2)%3))
    z=sum_gene(x,tx,mapping)
    y=np.log2(z+.5)
    for j in '137':
        yj=y.loc[:,y.columns.str.startswith(j+'-')]
        assert list(yj.columns.str.split(r'[LR]').str[0][::2])==list(yj.columns.str.split(r'[LR]').str[0][1::2])
        yield 'whisker_'+j,yj,yj.columns.str.contains('R_')


def hydrogel(folder,tx,mapping):
    info=(folder/'GSE148667.txt').read_text()
    ids=re.findall(r'\^SAMPLE = (GSM\d+)',info)
    titles=re.findall(r'!Sample_title = (.+)\n',info)
    data=[]
    with tarfile.open(folder/'GSE148667_RAW.tar') as f:
        assert len(ids)==len(titles)==len(f.getnames())==30
        for a,b in zip(ids,titles):
            name=next(k for k in f.getnames() if k.startswith(a+'_'))
            assert '/'+name+'\n' in info
            with gzip.GzipFile(fileobj=f.extractfile(name)) as h:
                v=pd.read_table(h,index_col=0).tpm
            data.append(v.rename(b.lower()))
    x=pd.concat(data,axis=1)
    assert x.notna().all().all() and x.columns.is_unique
    z=sum_gene(x,tx,mapping)
    y=np.log2(z+.5)
    def cols(text):
        return [f'day {text} replicate {j}' for j in [1,2,3]]
    for day in ['4','7']:
        for material in ['plastic','unpatterned','patterned','primary patterned']:
            group=day+' '+material
            ref='0 primary' if material.startswith('primary') else '0'
            yield f'{material}_{day}_v_0',y[cols(group)+cols(ref)],np.arange(6)<3
            if material in ('patterned','unpatterned'):
                yield f'{material}_{day}_v_plastic',y[cols(group)+cols(day+' plastic')],np.arange(6)<3
            if day=='7':
                yield f'{material}_7_v_4',y[cols(group)+cols('4 '+material)],np.arange(6)<3

def monolayer(folder):
    g=(folder/'GSE84158.txt').read_text()
    assert 'C1-Myoblasts, C2-Myotubes_Day3, C3-Myotubes_Day7' in g
    x=pd.read_table(folder/'GSE84158_gene_exp.diff.gz')
    v={}
    for (a,b),w in x.groupby(['sample_1','sample_2']):
        assert len(w)==23997 and w.gene.is_unique
        h=w.set_index('gene')
        for k,t in [(a,h.value_1),(b,h.value_2)]:
            if k in v:assert np.allclose(v[k],t.reindex(v[k].index))
            v[k]=t
    for a,b in [('C2','C1'),('C3','C1'),('C3','C2')]:
        yield a+'_v_'+b,np.log2(pd.concat([v[a],v[b]],axis=1)+.5),np.array([True,False])


def rankl(folder):
    g=(folder/'GSE149606.txt').read_text()
    names=re.findall(r'!Sample_title = Muscle cells, (\S+)',g)
    assert names==[k+'.'+str(i)for k in ['Control','RANKL']for i in [1,2,3]]
    x,w=[pd.read_table(folder/('GSE149606_C2C12_mRNAseq_'+k+'_counts.txt.gz'))for k in ['raw','normalized']]
    assert list(x.columns[1:])==list(w.columns[1:])==names
    assert x.GeneSymbol.equals(w.GeneSymbol)
    for v in [x,w]:
        assert v.iloc[:12625].notna().all().all() and v.iloc[12625:].isna().all().all()
    x=x.iloc[:12625];w=w.iloc[:12625]
    mask=np.arange(6)>=3
    a=as_symbol(np.log2(cpm(x[names])+.5),x.GeneSymbol)
    b=as_symbol(w[names],w.GeneSymbol)
    da=a.loc[:,mask].mean(axis=1)-a.loc[:,~mask].mean(axis=1)
    db=b.loc[:,mask].mean(axis=1)-b.loc[:,~mask].mean(axis=1)
    valid=a.mean(axis=1)>np.log2(5.5)
    print('normalized check',sum(valid),spearmanr(da[valid],db[valid]).statistic)
    yield 'RANKL',a,mask


def probe_h(folder,cache,out):
    out.mkdir(exist_ok=True,parents=True)
    r=rank(folder,cache,out)['cpm100']
    tx=transcript_map(folder);m=mapping(cache)
    fields=[];responses=[];details=[]
    for name,y,t in chain(whisker(folder,tx,m),rankl(folder),monolayer(folder),hydrogel(folder,tx,m)):
        y=normalize_alias(y)
        print(name,len(y),flush=True)
        u,a=summarize(name,y,t,r,phase='maturation')
        fields.append(u);responses+=a
        _,h,l=score(y,r)
        contrasts={'matched':h-l}
        if set(COREG)<=set(y.index):contrasts['four']=y.loc[COREG].mean(axis=0).to_numpy()
        if name.startswith('whisker'):
            for k in COREG+['Chrng','Myh3','Scn5a','Uchl1','Sln','Mymx','Tnfrsf12a','Fbxo32','Trim63']:
                if k in y.index:contrasts[k]=y.loc[k].values
        for k,v in contrasts.items():
            if sum(t)==1:continue
            w=evaluate(v,t,name.startswith('whisker'))
            details.append([name,k,*w])
    pd.DataFrame(fields).to_csv(out/'other_markers.csv',index=False,float_format='%.9g')
    pd.DataFrame(responses).to_csv(out/'other_responses.csv',index=False,float_format='%.9g')
    pd.DataFrame(details,columns=['contrast','target','effect','perm','n','drop_min','drop_max']).to_csv(
        out/'other_stability.csv',index=False,float_format='%.9g')


if __name__=='__main__':
    path,cache,out=map(Path,sys.argv[1:4])
    check(path,{**INPUT,**PH},'--fetch' in sys.argv)
    probe_h(path,cache,out)
