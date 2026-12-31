"""Independent method and tissue comparisons, with no new SBMA samples."""
from pathlib import Path
import numpy as np
import pandas as pd
import sys,gzip,csv,io,tarfile,re,xlrd
from nuclei import WEEKS,CAND,annotation,metadata,checked,save
from effects import published
from cells import GROUPS,EXTRA
CT=['Astrocyte','Neuron','OPC','NFO','MO','Microglia']
POS='Mbp Plp1 Mog Mag Mobp Opalin Ermn Cnp Mal Gjc2 Myrf Aspa Cldn11 Fa2h'
NEG='Rbfox1 Snap25 Syt1 Slc17a6 Gad1 Slc6a5 Gad2 Syp Elavl3 Stmn2 Slc32a1'

def cortex(folder):
    meta=metadata(folder,'GSE52564')
    labels=[p+str(i) for p in CT for i in [1,2]]
    assert meta['!Sample_title'][:12]==labels
    result=[]
    with tarfile.open(checked(folder,'GSE52564_RAW.tar')) as tf:
        for i,k in enumerate(labels):
            name=meta['!Sample_supplementary_file_1'][i].split('/')[-1]
            assert name==meta['!Sample_geo_accession'][i]+'_'+k+'.xls.gz'
            with tf.extractfile(name) as f:
                w=xlrd.open_workbook(file_contents=gzip.decompress(f.read()),on_demand=True)
            s=w.sheet_by_name('UCSC Genes FPKM')
            assert s.nrows==22463 and s.ncols==2
            v=pd.Series(s.col_values(1)[1:],index=s.col_values(0)[1:],name=k,dtype=float)
            assert v.min()>=0
            result.append(v[~v.index.duplicated(keep=False)])
            w.release_resources()
    d=pd.concat(result,axis=1,join='inner')
    assert d.notna().all().all()
    y=pd.DataFrame({'cortex_'+q:d[[q+'1',q+'2']].mean(axis=1) for q in CT})
    # Keep data without a log offset for assigning external reference sets.
    y['neuronal_reference']=(y.cortex_Neuron>=5)&(y.cortex_Neuron>=10*y[['cortex_Astrocyte','cortex_Microglia','cortex_NFO','cortex_MO']].max(axis=1))
    y['myelin_reference']=(y.cortex_MO>=5)&(y.cortex_MO>=10*y[['cortex_Astrocyte','cortex_Microglia','cortex_Neuron']].max(axis=1))
    return y.rename_axis('key').reset_index()

def tagged(folder,feat):
    m=metadata(folder,'GSE225308')
    assert m['!Sample_title'][:6]==['RNASeq, control-'+ip+', biological sample '+str(i) for i in range(1,4) for ip in ['IN','IP']]
    q=pd.read_csv(checked(folder,'GSE225308_GeneMatrix_RawCounts.txt.gz'),sep='\t',index_col=0).iloc[:,:6]
    assert q.index.is_unique and q.shape[1]==6
    assert [x.split('-RT-')[1].split('_')[0] for x in q.columns]==['naive-IN','naive-IP']*3
    assert all(x.kind=='i' for x in q.dtypes) and q.min().min()>=0
    cpm=q/q.sum(axis=0)*1e6
    r={}
    for i in range(3):
        ix=2*i
        r['tagged_l2_'+str(i+1)]=np.log2((cpm.iloc[:,ix+1]+.5)/(cpm.iloc[:,ix]+.5))
    d=pd.DataFrame(r)
    d['tagged_median']=d.median(axis=1)
    d['tagged_positive']=(d.iloc[:,:3]>0).sum(axis=1)
    d['input_cpm']=cpm.iloc[:,::2].mean(axis=1)
    d['tagged_cpm']=cpm.iloc[:,1::2].mean(axis=1)
    d['tagged_n_ge1']=(cpm.iloc[:,1::2]>=1).sum(axis=1)
    d['tagged_pooled']=np.log2((d.tagged_cpm+.5)/(d.input_cpm+.5))
    return d.rename_axis('id').reset_index()

def spinal(folder):
    """Read a dense text matrix by gene, retaining six control samples only."""
    g='GSE103892'
    meta=metadata(folder,g)
    names=meta['!Sample_title'][:6]
    assert names==['f1','m1','M4','M5','F3','F4']
    with gzip.open(checked(folder,g+'_series_matrix.txt.gz'),'rt') as f:
        a=next(r for r in csv.reader(f,delimiter='\t') if r and r[0]=='!Sample_characteristics_ch1' and r[1].startswith('group:'))
        assert a[1:7]==['group: Control']*6
    t=pd.read_csv(checked(folder,g+'_Sample_Cell_Cluster_Information.txt.gz'),sep='\t',index_col=0)
    assert t.index.is_unique and len(t)==18000
    t['sample']=t.index.str.split('_').str[0]
    typ=t['cell.type'].fillna('x')
    t['gate']=typ.where(~typ.str.match(r'^[DMV][EICM]-?[0-9]+$'),'neurons')
    col=['Oligos','neurons','astrocytes','microglia','OPC']
    rows=[];gene=[];det=[]
    with gzip.open(checked(folder,g+'_Expression_Count_Matrix.txt.gz'),'rt') as f:
        bar=next(csv.reader([next(f)],delimiter='\t'))[1:]
        assert len(bar)==len(t) and set(bar)==set(t.index)
        t=t.loc[bar]
        mask=t['sample'].isin(names)
        assert mask.sum()==4500
        idx=[np.flatnonzero(mask&t.gate.eq(k)) for k in col]
        print('GSE103892 controls',dict(zip(col,list(map(len,idx)))),flush=True)
        for line in f:
            k,values=line.rstrip().split('\t',1)
            z=np.fromstring(values,dtype=np.int32,sep='\t')
            assert z.size==len(t) and z.min()>=0
            gene.append(k.strip('"'))
            rows.append([z[subset].sum() for subset in idx])
            det.append([np.mean(z[subset]>0) for subset in idx])
    a=pd.DataFrame(rows,index=gene,columns=col)
    norm=(1e6*a/a.sum()).add_prefix('sn_cpm_')
    b=pd.DataFrame(det,index=gene,columns=col).add_prefix('sn_pct_')
    y=pd.concat([norm,b],axis=1)
    return y[~y.index.duplicated(keep=False)].rename_axis('key').reset_index()

def merge(folder,cache,out):
    f=annotation(folder)
    a=f.merge(tagged(folder,f),on='id',how='left',validate='1:1')
    a=a.merge(cortex(folder),on='key',how='left',validate='1:1')
    a=a.merge(spinal(folder),on='key',how='left',validate='1:1')
    assert len(a)==len(f) and all(a.id==f.id)
    a.to_csv(Path(cache)/'reference.tsv.gz',sep='\t',index=False)
    report(folder,a,out)

def reference(cache):
    a=pd.read_csv(Path(cache)/'reference.tsv.gz',sep='\t',low_memory=False)
    return a

def report(folder,a,out):
    p=published(folder)[6]
    top=p.key[:20].tolist()
    groups={'top20':top,'five':CAND,'oligodendrocyte_markers':POS.split(),'neuronal_markers':NEG.split(),
            'all_upper100':p.key[:100].tolist(),'all_lower100':p.key[-100:].tolist()}
    rows=[]
    for k,v in groups.items():
        x=a[a.key.isin(v)]
        avail=x.dropna(subset=['tagged_median'])
        good=avail[avail.input_cpm+avail.tagged_cpm>=2]
        cortex=x.dropna(subset=['cortex_Neuron','cortex_MO'])
        spinal=x.dropna(subset=['sn_cpm_Oligos','sn_cpm_neurons'])
        rows.append(dict(group=k,targets=len(v),tagged_matched=len(avail),tagged_expressed=len(good),
            median_tagged_log2=good.tagged_median.median(),tagged_up=(good.tagged_median>0).sum(),
            all_pairs_up=(good.tagged_positive==3).sum(),all_pairs_down=(good.tagged_positive==0).sum(),
            cpm_ge1_all_three=(good.tagged_n_ge1==3).sum(),cortex_matched=len(cortex),
            cortical_MO_higher=(cortex.cortex_MO>cortex.cortex_Neuron).sum(),cortical_MO_ge1=(cortex.cortex_MO>=1).sum(),
            nuclei_matched=len(spinal),sn_OL_higher=(spinal.sn_cpm_Oligos>spinal.sn_cpm_neurons).sum()))
    names=list(dict.fromkeys(top+POS.split()+NEG.split()+CAND))
    show=a.set_index('key').loc[names].reset_index()
    save(out,'references',rows)
    save(out,'localization',show[['key','id','span','input_cpm','tagged_cpm','tagged_median',
        'tagged_l2_1','tagged_l2_2','tagged_l2_3','tagged_positive','tagged_n_ge1',
        'cortex_Neuron','cortex_OPC','cortex_NFO','cortex_MO','cortex_Astrocyte','cortex_Microglia',
        'sn_cpm_Oligos','sn_cpm_neurons','sn_pct_Oligos','sn_pct_neurons']])

if __name__=='__main__':
    assert __debug__ and len(sys.argv)==4
    merge(*sys.argv[1:])
