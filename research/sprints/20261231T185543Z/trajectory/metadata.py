"""E-MTAB-15765/15768, study design and file-link checks only. Never relabel samples."""
import sys, re, json, hashlib
import xml.etree.ElementTree as et
from pathlib import Path
import numpy as np
import pandas as pd
from source import checked, save, sources

def tab(folder,name):
    return pd.read_table(checked(folder,name),dtype=str,keep_default_na=False)

def listed(obj):
    if isinstance(obj,list):
        for item in obj:
            yield from listed(item)
    if isinstance(obj,dict):
        if 'path' in obj and 'size' in obj:
            yield obj['path']
        for v in obj.values():
            yield from listed(v)

def audit(folder,out):
    checks=[]
    def record(name,observed,denom,unit='runs'):
        checks.append(dict(study=acc,field=name,count=int(observed),of=int(denom),unit=unit))
    designs=[]
    for acc,prj,n in [('E-MTAB-15765','PRJEB100995',48),('E-MTAB-15768','PRJEB101001',36)]:
        doc=json.loads(checked(folder,acc+'.json').read_text())
        assert doc['accno']==acc
        files=set(listed(doc))
        d=tab(folder,acc+'.sdrf.txt')
        a=tab(folder,prj+'_links.tsv').set_index('run_accession')
        assert a.index.is_unique and len(a)==n and len(d)==2*n
        for key in ['study_accession','library_layout','library_strategy','library_selection']:
            assert a[key].nunique()==1
        assert a.study_accession.iloc[0]==prj and a.library_layout.iloc[0]=='PAIRED'
        sm={}
        for r in sources():
            if r['file'].startswith(prj+'_') and r['file'].endswith('.xml'):
                for v in et.parse(checked(folder,r['file'])).findall('SAMPLE'):
                    assert v.get('accession') not in sm
                    sm[v.get('accession')]=v
        assert set(sm)==set(a.secondary_sample_accession) and len(sm)==n
        runs=d.groupby('Comment[ENA_RUN]')
        assert set(runs.groups)==set(a.index) and runs.size().eq(2).all()
        changing=set(runs.nunique().max().loc[lambda v:v>1].index)
        assert changing=={'Scan Name','Comment[SUBMITTED_FILE_NAME]','Comment[FASTQ_URI]'}
        assert d['Scan Name'].is_unique and d['Scan Name'].eq(d['Comment[SUBMITTED_FILE_NAME]']).all()
        s=runs.first().sort_index()
        a=a.loc[s.index]
        for k,q in [('Source Name','sample_title'),('Comment[ENA_SAMPLE]','secondary_sample_accession'),
                    ('Comment[BioSD_SAMPLE]','sample_accession'),('Comment[ENA_EXPERIMENT]','experiment_accession')]:
            assert s[k].is_unique and s[k].eq(a[q]).all()
            record('ENA match '+k,n,n)
        assert s['Characteristics[genotype]'].eq(s['Factor Value[genotype]']).all()
        record('factor agrees with genotype characteristic',n,n)
        labels=[]
        md={}
        for run,z in a.iterrows():
            names=[Path(c).name for c in z.submitted_ftp.split(';')]
            assert sorted(names)==sorted(runs.get_group(run)['Scan Name']) and len(names)==2
            assert sorted(z.fastq_ftp.split(';'))==sorted(x.removeprefix('ftp://') for x in runs.get_group(run)['Comment[FASTQ_URI]'])
            for nm,m in zip(names,z.submitted_md5.split(';'),strict=True):
                assert nm not in md and re.fullmatch('[a-f0-9]{32}',m)
                md[nm]=m
            xml=sm[z.secondary_sample_accession]
            assert xml.findtext('IDENTIFIERS/EXTERNAL_ID')==z.sample_accession
            assert xml.get('alias')==z.sample_alias==acc+':'+z.sample_title
            attrs={x.findtext('TAG'):x.findtext('VALUE') or '' for x in xml.iter('SAMPLE_ATTRIBUTE')}
            labels.append(attrs)
        labels=pd.DataFrame(labels,index=s.index).fillna('')
        record('ENA submitted filename matches SDRF',len(md),2*n,'files')
        record('ENA FASTQ URI set matches SDRF',n,n)
        record('distinct ENA submitted digests',len(set(md.values())),2*n,'files')
        for k in ['genotype','developmental stage','growth condition','age','individual','genetic modification']:
            label='Characteristics['+k+']'
            if label in s:
                j=labels[k].eq(s[label])
                record('ENA XML equals SDRF '+k,j.sum(),n)
        c=s['Characteristics[genotype]']
        if n==48:
            b=tab(folder,'Metadata_SBMA_iPSC_MN_merged.tsv')
            assert len(b)==n and b.Sample_ID.is_unique
            for mate in ['R1','R2']:
                f=b['FASTQ_'+mate]
                assert f.eq(b.Sample_ID+'_'+mate+'.fastq.gz').all()
                record(mate+' merged MD5 equals ENA submitted MD5',f.map(md).eq(b['MD5_'+mate]).sum(),n,'files')
            assert set(b.FASTQ_R1)|set(b.FASTQ_R2)==set(md)
            record('merged label SBMA',b.Genotype.eq('SBMA').sum(),n)
            record('merged stage iPSC',b.Day.eq('iPSC').sum(),n)
            record('merged distinct replicate numbers',b.Replicate.nunique(),n)
            m=re.findall(r'MD5 \(([^)]+)\) = (\w+)',checked(folder,'Processed_File_Checksums.txt').read_text())
            for name,h in m:
                if name in files:
                    with checked(folder,name).open('rb') as f:
                        assert hashlib.file_digest(f,'md5').hexdigest()==h
            record('named in checksum list and present with verified MD5',sum(x in files for x,_ in m),len(m),'tables')
            record('ProcessedData_d28.csv present in BioStudies listing','ProcessedData_d28.csv' in files,1,'tables')
            record('SDRF references d28T processed table',s['Derived Array Data File'].eq('ProcessedData_d28T.csv').sum(),n)
            g=s.Description.str.extract(r'^(iPSC|d7|d14|d21|d28T|d28)_(Control|SBMA)_([1-4])$')
            assert g.notna().all().all()
            stage=g[0]
            cat=c.map({'SBMA':'SBMA','wild type genotype':'Control'})
            alt=g[1]
            order=['iPSC','d7','d14','d21','d28T','d28']
            expstage=stage.map(lambda x:'iPSC' if x=='iPSC' else 'Day '+x[1:].rstrip('T')+' Motor Neuron')
            record('description day agrees with developmental stage',s['Characteristics[developmental stage]'].eq(expstage).sum(),n)
            record('DHT treatment in SDRF',s['Characteristics[growth condition]'].eq('DHT Treatment').sum(),n)
            record('distinct descriptions',s.Description.nunique(),n)
            record('SDRF and description agree on group',cat.eq(alt).sum(),n)
            record('ENA XML genotype and description agree on group',labels.genotype.eq(c).mul(cat.eq(alt)).sum(),n)
            record('agree at d7 d14 d21',cat.eq(alt)[stage.isin(order[1:4])].sum(),stage.isin(order[1:4]).sum())
            both=['Control','SBMA']
        else:
            g=s['Scan Name'].str.extract(r'^(\d+)-(3m|12m|18m)-(WT|AR20|AR100)-([1-4])_R[12]\.fastq\.gz$')
            assert g.notna().all().all() and not g.duplicated([1,2,3]).any()
            stage=g[1]
            alt=g[2]
            cat=c.map({'wild type genotype':'WT','AR20 non-pathogenic':'AR20','AR100 pathogenic':'AR100'})
            order=['3m','12m','18m']
            both=['WT','AR20','AR100']
            assert stage.eq(s['Characteristics[age]'].str.replace(' months','m',regex=False)).all()
            ind=s['Characteristics[individual]'].str.replace(' ','',regex=False)
            record('individual field nonempty',ind.ne('').sum(),n)
            record('individual equals file group and age after whitespace removal',ind.eq(alt+'_'+stage).sum(),n)
            record('individual group equals file group',ind.str.split('_').str[0].eq(alt).sum(),n)
            record('SDRF and filename agree on group',cat.eq(alt).sum(),n)
            record('ENA XML genotype and filename agree on group',labels.genotype.eq(c).mul(cat.eq(alt)).sum(),n)
        assert cat.notna().all() and alt.notna().all()
        for label in order:
            use=stage.eq(label)
            for x in both:
                for y in both:
                    designs.append(dict(study=acc,stage=label,factor=x,description_or_filename=y,runs=(use&cat.eq(x)&alt.eq(y)).sum()))
        for name,group in [('factor',cat),('description' if n==48 else 'filename',alt)]:
            z=pd.get_dummies(stage,dtype=int).to_numpy()
            w=pd.get_dummies(group,dtype=int).to_numpy()
            record(name+' additive rank with stage',np.linalg.matrix_rank(np.c_[z,w]),z.shape[1]+w.shape[1]-1,'columns')
            record(name+' stage by group cells occupied',(z.T @ w>0).sum(),z.shape[1]*w.shape[1],'cells')
    save(out,'archive_checks',checks)
    save(out,'group_crosswalk',designs)

if __name__=='__main__':
    audit(*sys.argv[1:])
