"""Additional control datasets and related human models. Aggregate output only.
Usage: python holdout.py cache_folder [output_directory]. See holdout-plan.md.
"""
from pathlib import Path
from urllib.request import urlopen
from urllib.parse import unquote
import sys,gzip,csv,hashlib,io,tarfile
from itertools import product
import numpy as np
import pandas as pd

TARGETS=['SLN','ATP2A1','ATP2A2','CHRNG','CHRNE','MYOG','ACTN3','EDA2R','UTRN','STAB2']
DEN=TARGETS[1:4]
HERE=Path(__file__).resolve().parent


def downloads(folder):
    paths={}
    with (HERE/'other_inputs.tsv').open() as f:
        for row in csv.DictReader(f,delimiter='\t'):
            dest=folder/row['series']/row['file']
            if not dest.exists():
                dest.parent.mkdir(parents=True,exist_ok=True)
                with urlopen(row['url'],timeout=120) as stream:
                    b=stream.read(16000000)
                    assert hashlib.sha256(b).hexdigest()==row['sha256'],dest.name
                    dest.write_bytes(b)
            assert hashlib.sha256(dest.read_bytes()).hexdigest()==row['sha256'],dest.name
            paths[row['key']]=dest
    return paths


def metadata(file):
    with gzip.open(file,'rt') as f:
        lines=[r for r in csv.reader(f,delimiter='\t') if r and r[0].startswith('!Sample_')]
    cols={}
    for key,*vals in lines:
        if key=='!Sample_characteristics_ch1':
            q={s.split(': ')[0] for s in vals}
            if len(q)!=1:continue
            key,=q
            vals=[s.split(': ',1)[-1] for s in vals]
        else:key=key[8:]
        if key not in cols:cols[key]=vals
    return pd.DataFrame(cols)


def ids(X,col):
    names=X[col].str.upper()
    mapping={}
    for g in TARGETS:
        key,=X.index[names.eq(g)]
        mapping[key]=g
    return mapping


def source(files):
    # Symbol columns from the same species supply 1:1 stable ID lookups.
    old=pd.read_csv(files['aging'],index_col=0,sep='\t')
    mid=ids(old,'gene_symbol')
    old=old.drop(columns=['gene_symbol'])
    md=metadata(files['aging_md']).set_index('title')
    assert md.index.is_unique and set(md.index)==set(old.columns)
    v=md.age.str.split().str[-1]+'m'
    assert (v==v.index.str.split('_').str[0]).all()
    pairs=[(str(y)+'m','8m') for y in [18,22,24,26,28]]
    yield 'age','GSE145480',old,mid,v,None,pairs

    load=pd.read_csv(files['load'],sep='\t',comment='#',index_col=0).iloc[:,5:]
    md=metadata(files['load_md'])
    md.index=md.description+'.bam'
    assert md.index.is_unique and set(md.index)==set(load)
    assert md['Sex'].eq('female').all()
    v=md.genotype+'_'+md.intervention
    assert v.nunique()==6 and v.value_counts().eq(3).all()
    pairs=[(g+'_'+i,g+'_ctrl') for g in ['flox','mKO'] for i in ['unloading_10days','reloading_3days']]
    pairs+=[(g+'_reloading_3days',g+'_unloading_10days') for g in ['flox','mKO']]
    yield 'load','GSE273092',load,mid,v,None,pairs

    cells=pd.read_csv(files['cells'],sep='\t',index_col=0)
    hid=ids(cells,'external_gene_name')
    cells=cells.iloc[:,3:]
    md=metadata(files['cells_md'])
    md.index=md.description.str.split(': ').str[-1].str.replace('.','-',regex=False)
    assert md.index.is_unique and set(md.index)==set(cells)
    line=md.title.str.split(',').str[0]
    assert set(line)=={'SB3','SB17','H179','H180'}
    label=line.map(lambda s:'case' if s.startswith('SB') else 'control')
    drug=md.treatment.map({'24 hrs ARD-1676':'drug','24 hrs vehicle':'vehicle'})
    assert not drug.isna().any()
    units=line+'_'+drug
    assert units.value_counts().eq(3).all() and units.nunique()==8
    v=label+'_'+drug
    pairs=[('case_vehicle','control_vehicle'),('case_drug','control_drug'),
           ('case_drug','case_vehicle'),('control_drug','control_vehicle'),
           ('case_drug','control_vehicle')]
    yield 'induced','GSE297069',cells,hid,v,units,pairs

    # Only the gene-count platform. The circRNA submission is a different
    # measurement of the same labeled groups, not a second ALS cohort.
    md=metadata(files['als_md'])
    assert md.platform_id.eq('GPL24676').all()
    md.index=md.supplementary_file_1.map(lambda s:Path(unquote(s)).name)
    assert md.index.is_unique and md.index.str.endswith('geneCOUNT.txt.gz').all()
    alt=metadata(files['als_circ_md'])
    assert set(alt.title.str.removeprefix('circRNA '))==set(md.title)
    cols={}
    with tarfile.open(files['als']) as tar:
        for r in tar.getmembers():
            if r.name not in md.index:continue
            data=pd.read_csv(tar.extractfile(r),compression='gzip',index_col=0,sep='\t')
            assert len(data.columns)==1 and data.index.is_unique
            cols[r.name]=data.iloc[:,0]
    X=pd.DataFrame(cols)
    assert set(X)==set(md.index)
    v=md['disease state']
    assert v.value_counts().to_dict()=={'Healthy':5,'ALS':5}
    yield 'ALS','GSE215424',X,hid,v,None,[('ALS','Healthy')]


def gap(files,out):
    md=metadata(files['gap_md'])
    roster=pd.read_csv(files['gap_list'],sep='\t')
    members=roster[roster['#Archive/File']=='File']
    assert md.pathology.value_counts().to_dict()=={'ALS':6,'Healthy':6}
    assert len(members)==12 and members.Name.is_unique
    assert set(members.Name)==set(md.supplementary_file.map(lambda s:unquote(s.split('/')[-1])))
    assert set(members.Name.str.split('_').str[0])==set(md.geo_accession)
    size=int(roster.loc[roster['#Archive/File']=='Archive','Size'].item())
    blocks=sum(1+(int(s)+511)//512 for s in members.Size)
    # One 512-byte header per file, round file bodies to 512, two end
    # records and conventional blocking to 20-record output units.
    assert ((blocks+2+19)//20)*10240==size
    row=dict(series='GSE122261',matrix_columns=len(md),ALS=6,healthy=6,
             SBMA_labeled=0,manifest_files=len(members),archive_bytes=size,
             bytes_after_listed_tar_members=size-blocks*512)
    pd.DataFrame([row]).to_csv(out/'archive_check.csv',index=False)

def ratio(a,b):
    if a.min()<=0 or b.min()<=0:return float('nan')
    return a[0]*b[1]/a[1]/b[0]


def scales(x):
    yield 'CPM',1e6*x/x.sum()
    keep=x.loc[(x>0).all(axis=1)]
    assert len(keep)>1000
    gm=np.exp(np.log(keep).mean(axis=1))
    sf=keep.div(gm,axis=0).median(axis=0)
    yield 'MR',x/sf


def run(files,out):
    out.mkdir(exist_ok=True,parents=True)
    gap(files,out)
    pairs=[]
    means=[]
    signals=[]
    for study,gse,x,mapping,label,group,contrasts in source(files):
        assert not x.isna().any().any() and x.index.is_unique and x.columns.is_unique
        assert (x>=0).all().all() and x.sum().gt(0).all()
        target=pd.Index(list(mapping))
        print(gse,x.shape,'missing',sorted(mapping[i] for i in target if i not in x.index),flush=True)
        assert set(target)<=set(x.index)
        for scale,y in scales(x):
            yy=y.loc[target].rename(index=mapping)
            unit=label
            if group is not None:
                assert label.groupby(group).nunique().eq(1).all()
                yy=yy.T.groupby(group).mean().T
                unit=label.groupby(group).first()
            assert set(unit.index)==set(yy)
            xby={k:yy.loc[:,unit.index[unit.eq(k)]] for k in sorted(unit.unique())}
            if scale=='CPM':
                for k,df in xby.items():
                    for g in TARGETS:
                        row=df.loc[g].to_numpy()
                        means.append(dict(series=gse,group=k,n=len(row),gene=g,positive=int(sum(row>0)),
                                          mean_CPM=row.mean(),median_CPM=np.median(row)))
            for case,ctrl in contrasts:
                X,Y=xby[case],xby[ctrl]
                n,m=X.shape[1],Y.shape[1]
                tag=dict(series=gse,condition=case,reference=ctrl,scale=scale,n=n,n_ref=m)
                paired=(study=='induced' and case.split('_')[0]==ctrl.split('_')[0])
                if paired:assert list(X.columns.str.split('_').str[0])==list(Y.columns.str.split('_').str[0])
                for name in TARGETS:
                    u,v=X.loc[name].to_numpy(),Y.loc[name].to_numpy()
                    signals.append({**tag,'gene':name,'fold':u.mean()/v.mean() if v.mean()>0 else np.nan})
                for g in DEN:
                    a=X.loc[['SLN',g]].to_numpy()
                    b=Y.loc[['SLN',g]].to_numpy()
                    av,bv=a.mean(axis=1),b.mean(axis=1)
                    omit=[ratio(np.delete(a,i,axis=1).mean(axis=1),np.delete(b,j,axis=1).mean(axis=1))
                          for i,j in product(range(n),range(m)) if not paired or i==j]
                    valid=[v for v in omit if np.isfinite(v)]
                    geo=(np.exp(np.log(a[0]/a[1]).mean()-np.log(b[0]/b[1]).mean())
                         if min(a.min(),b.min())>0 else np.nan)
                    pairs.append({**tag,'divisor':g,'fold':ratio(av,bv),'geometric':geo,'finite_deletions':len(valid),
                                  'all_deletions':len(omit),'min':min(valid,default=np.nan),
                                  'max':max(valid,default=np.nan),
                                  'plus_01':ratio(av+.1,bv+.1) if scale=='CPM' else np.nan,
                                  'min_detect':min((a>0).mean(axis=1).min(),(b>0).mean(axis=1).min())})
    def save(rows,file):pd.DataFrame(rows).to_csv(out/(file+'.csv'),float_format='%.9g',index=False)
    save(pairs,'other_ratios')
    save(means,'other_means')
    save(signals,'other_folds')
    print(pd.DataFrame(pairs).query('scale=="CPM"').pivot(index=['series','condition','reference'],
          columns='divisor',values='fold').round(3).to_string())


if __name__=='__main__':
    if not __debug__:raise ValueError('Keep assertions enabled')
    run(downloads(Path(sys.argv[1])),Path(sys.argv[2]) if len(sys.argv)>2 else HERE/'results')
