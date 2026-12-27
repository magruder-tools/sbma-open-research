"""Read GSE297069 and the two spreadsheets accompanying Fig. 5.
Download official sources to an external cache; never publish individual libraries.
"""
import sys,hashlib,urllib.request,csv,gzip,re
from pathlib import Path
from collections import Counter
import numpy as np
import openpyxl
import pandas as pd

SRC=Path(__file__).resolve().parent
PMC='https://pmc-oa-opendata.s3.amazonaws.com/PMC12664462.1/'
FIXED={
    'book':('mmc2.xlsx',PMC+'mmc2.xlsx','23d24ef897532841b7e8a5e68d2690953b7343afda6fe667ef64a633e10ee891'),
    'pdf':('article.pdf',PMC+'PMC12664462.1.pdf','351f09f36a14565b3d8c4a66a57b837754b9ffa45e168cdc53e6045ad5dc91c1'),
    'image':('gr5.jpg','https://cdn.ncbi.nlm.nih.gov/pmc/blobs/7231/12664462/a5237cb3293b/gr5.jpg',
             '62aa792f3567fe74a03a0b694a621d5b04e6ad0f7194a9b03a18c132934a384f')}
with (SRC.parent/'reversal'/'other_inputs.tsv').open() as f:
    for row in csv.DictReader(f,delimiter='\t'):
        if row['key'] in ('cells','cells_md'):
            FIXED[row['key']]=(row['file'],row['url'],row['sha256'])
EXCEPTIONS={'PCDH1','ENSG00000273312','LINC01886','LINC01894'}


def get(folder,name):
    fname,url,sha=FIXED[name]
    path=folder/fname
    if not path.exists():
        folder.mkdir(exist_ok=True,parents=True)
        with urllib.request.urlopen(url,timeout=130) as r:content=r.read(30000000)
        assert hashlib.sha256(content).hexdigest()==sha,url
        path.write_bytes(content)
    assert hashlib.sha256(path.read_bytes()).hexdigest()==sha,fname
    return path


def reported(folder):
    book=openpyxl.load_workbook(get(folder,'book'),data_only=True,read_only=True)
    assert book.sheetnames==['Supplemental Table 1','Supplemental Table 2']
    first,second=(list(s.values) for s in book.worksheets)
    assert first[0][1]==first[0][6]==second[0][1]=='SBMAv_VS_WT_log2FoldChange'
    assert second[0][3]=='SBMAt_vs_SBMAv_log2FoldChange'
    blocks=[r[j:j+3] for j in (0,5) for r in first[1:] if r[j]]
    main=pd.DataFrame(blocks,columns=['gene','d','d_adj']).set_index('gene')
    assert main.index.is_unique and len(main)==1220
    assert main.d.gt(1).sum()==763 and main.d.lt(-1).sum()==457
    assert main.d_adj.lt(.05).all()
    data=[(i,*r) for i,r in enumerate(second[1:],2) if r[0]]
    selection=pd.DataFrame(data,columns=['row','gene','d','d_adj','t','t_adj']).set_index('gene')
    assert selection.index.is_unique and len(selection)==72 and selection.d.is_monotonic_increasing
    assert selection.t.abs().gt(1).all() and selection.t_adj.lt(.05).all()
    assert EXCEPTIONS<=set(selection.index)
    diff=selection[['d','d_adj']]-main.loc[selection.index]
    assert diff.abs().max().max()<1e-9
    selection['exception']=selection.index.isin(EXCEPTIONS)
    return main,selection


def matrix(folder):
    counts=pd.read_csv(get(folder,'cells'),index_col=0,sep='\t')
    with gzip.open(get(folder,'cells_md'),'rt') as f:
        entries=[r for r in csv.reader(f,delimiter='\t') if r and r[0].startswith('!Sample_')]
    def field(name):
        out,=[r[1:] for r in entries if r[0]=='!Sample_'+name]
        return pd.Series(out)
    labels=field('title')
    line=labels.str.split(',').str[0]
    assert set(line)=={'H179','H180','SB3','SB17'}
    drug=labels.str.contains('ARD-1676')
    dose,=[r[1:] for r in entries if r[1].startswith('treatment: ')]
    assert pd.Series(dose).str.contains('ARD-1676').equals(drug)
    rep=labels.str.extract(r'rep\s*(\d+)',expand=False)
    id=field('description').str.split(': ').str[-1].str.replace('.','-',regex=False)
    group=pd.DataFrame({'line':line,'case':line.str.startswith('SB'),'drug':drug,'rep':rep,'id':id}).set_index('id')
    assert group.index.is_unique and len(group)==24
    assert group.groupby(['line','drug']).rep.nunique().eq(3).all()
    assert group.groupby('line').case.nunique().eq(1).all()
    assert set(counts.columns[3:])==set(group.index)
    x=counts[group.index]
    assert x.index.is_unique and all(x.dtypes.apply(lambda c: c.kind in 'iu'))
    assert (x>=0).all().all() and x.sum().gt(0).all()
    return x,group,counts.external_gene_name


def mapping(names,genes,mode='first'):
    # The table uses SYMBOL_ENSG... suffixes for disambiguation. For the two
    # bare symbols with multiple hits, compare first row vs last or exclusion.
    byname={}
    for ident,label in names.items():
        if not pd.isna(label):byname.setdefault(label,[]).append(ident)
    result={}
    ambiguous=[]
    for label in genes:
        if label in names.index:
            result[label]=label
        elif re.search(r'_(ENSG\d+)$',label):
            head,ident=label.rsplit('_',1)
            assert names.loc[ident]==head
            result[label]=ident
        else:
            choices=byname[label]
            if len(choices)>1:
                ambiguous.append(label)
                if mode=='drop':continue
            result[label]=choices[-1] if mode=='last' else choices[0]
    return result,ambiguous


def normalizations(x):
    pos=x[(x>0).all(axis=1)]
    assert len(pos)>10000
    sf=pos.div(np.exp(np.log(pos).mean(axis=1)),axis=0).median(axis=0)
    assert sf.gt(0).all()
    yield 'MR',x/sf
    yield 'CPM',1e6*x/x.sum()


def publish(df,folder,name):
    folder.mkdir(exist_ok=True,parents=True)
    df.to_csv(folder/(name+'.csv'),index=False,float_format='%.9g',lineterminator='\n')


if __name__=='__main__':
    if not __debug__:raise ValueError('Keep assertions enabled')
    destination=Path(sys.argv[1])
    for key in FIXED:print(key,get(destination,key))
    table,r=reported(destination)
    counts,meta,names=matrix(destination)
    print('Table 1, Table 2, matrix',table.shape,r.shape,counts.shape)
    print('ambiguous symbols',mapping(names,table.index)[1])
