"""Aggregate library identity markers and technical matching; no read-level outputs."""
from crosswalk import *
from scipy.optimize import linear_sum_assignment
PANELS={
    'muscle':['Acta1','Ckm','Ttn','Myh1','Myh2','Myh4','Tnni2','Tnnt3','Myl1','Atp2a1','Ryr1','Casq1','Des'],
    'sex_Y':['Ddx3y','Eif2s3y','Uty','Kdm5d'],'Xist':['Xist'],
    'neurosecretory':['Chga','Chgb','Scg2','Scg3','Syp','Prph','Snap25','Syt1'],
    'proliferation':['Mki67','Top2a','Cdc45','Ccnb1','Mcm2','Pcna'],
    'coregulators':['Kdm1a','Prmt6','Ar'],
    'muscle_context':['Myh7','Pvalb','Adipoq','Myog','Pax7','Sln','Col1a1','Myod1','Pdgfra']}
arms=['WT']*4+['AR100Q']*3+['amiR']*5
def retrieve(a):
    r,n,sf,s1=inputs(a)
    f=pd.read_csv(a.inputs/f'fingerprint_R{a.mate}.tsv',sep='\t',keep_default_na=False).set_index('gene_id')
    ids=pd.read_csv(a.out/f'read_prefixes_R{a.mate}.tsv',sep='\t')
    assert f.index.is_unique
    samples=ids.gsm.to_numpy()
    genealogy=f.pop('gene')
    f.columns=samples
    assert np.all(f.sum().values==ids.full_records.values)
    f=f.drop(index=['conflict','unknown'])
    return r,n,s1,f,genealogy,ids
def metadata(a,r,f,genealogy,ids):
    with gzip.open(a.inputs/'GSE193539_series_matrix.txt.gz','rt') as stream:
        rows=[row for row in csv.reader(stream,delimiter='\t') if row]
    one={k:v for k,*v in rows}
    char={}
    for k,*v in rows:
        if k=='!Sample_characteristics_ch1':
            char[v[0].split(': ')[0]]=[q.split(': ',1)[1] for q in v]
    assert one['!Sample_geo_accession']==list(f.columns)
    assert char['genotype']==['wt']*4+['AR100Q']*8
    assert char['treatment']==['no']*4+['Saline']*3+['amiR LSD1 + PRMT6']*5
    enum=pd.read_csv(a.inputs/'PRJNA796563.tsv',sep='\t').set_index('library_name').loc[f.columns]
    assert (ids.run.values==enum.run_accession.values).all()
    sr=list(dict.fromkeys(v[0] for k,*v in rows if k=='!Sample_relation'))
    for k,*v in rows:
        if k=='!Sample_relation' and v[0].startswith('SRA'):
            assert [s.split('=')[-1] for s in v]==list(enum.experiment_accession)
        if k=='!Sample_relation' and v[0].startswith('BioSample'):
            assert [s.rsplit('/',1)[-1] for s in v]==list(enum.sample_accession)
    other=pd.read_csv(a.inputs/'PRJNA914643.tsv',sep='\t')
    assert set(enum.base_count/enum.read_count)=={302}
    assert set(other.base_count/other.read_count)=={202}
    checks=[]
    for k in ['sample_accession','experiment_accession','run_accession','fastq_md5']:
        def values(d):return {q for v in d[k] for q in v.split(';')}
        checks.append(dict(field=k,n_GSE193539=len(values(enum)),n_GSE221480=len(values(other)),common=len(values(enum)&values(other))))
    save(a,'archive_overlap',checks)
    out=pd.DataFrame(dict(GSM=ids.gsm,SRR=ids.run,SRX=enum.experiment_accession.values,
           biosample=enum.sample_accession.values,title=one['!Sample_title'],genotype=char['genotype'],
           treatment=char['treatment'],tissue=char['tissue'],nominal_column=r.columns,
           bases=enum.base_count.values,paired_spots=enum.read_count.values,bases_per_spot=(enum.base_count/enum.read_count).values,
           sum_matrix=r.sum().values,prefix_total=ids.full_records,assigned=f.sum().values))
    save(a,f'archive_crosswalk_R{a.mate}',out)
def matching(a,f,r,genealogy):
    candidates={k for z in PANELS.values() for k in z}
    genes=f.index.intersection(r.index)
    # Restrict to genes with at least 50 total prefix reads, irrespective of groups.
    use=genes[f.loc[genes].sum(axis=1)>=50]
    seq=f.loc[use].to_numpy(float)*1.e6/f.sum().to_numpy()
    mat=r.loc[use].to_numpy(float)*1.e6/r.sum().to_numpy()
    x=np.log2(seq+5)
    y=np.log2(mat+5)
    results=[];allpairs=[]
    for subset,mask in [('expressed',np.ones(len(use),bool)),('exclude_panels',~genealogy.loc[use].isin(candidates).to_numpy()),
                        ('odd',np.asarray([int(k[7:])%2==1 for k in use])),('even',np.asarray([int(k[7:])%2==0 for k in use]))]:
        for analysis in ['all_between','within_nominal_group']:
            xx=x[mask].copy();yy=y[mask].copy()
            cohorts=[range(12)] if analysis=='all_between' else [range(4),range(4,7),range(7,12)]
            for g in cohorts:
                xx[:,g]-=xx[:,g].mean(axis=1,keepdims=True);yy[:,g]-=yy[:,g].mean(axis=1,keepdims=True)
            sim=np.corrcoef(xx.T,yy.T)[:12,12:]
            if analysis=='within_nominal_group':
                sim[np.array(arms)[:,None]!=np.array(arms)[None,:]]=-np.inf
            i,j=linear_sum_assignment(sim,maximize=True)
            assert np.array_equal(i,np.arange(12))
            if subset=='expressed':
                for m,n in np.ndindex(sim.shape):
                    if np.isfinite(sim[m,n]):
                        allpairs.append(dict(analysis=analysis,GSM=f.columns[m],column=r.columns[n],correlation=sim[m,n]))
            for k in range(12):
                hit=sim[k].argmax()
                results.append(dict(subset=subset,n_genes=mask.sum(),analysis=analysis,GSM=f.columns[k],nominal=r.columns[k],
                  best_individual=r.columns[hit],best_joint=r.columns[j[k]],best_joint_nominal_match=j[k]==k,
                  best_individual_same_arm=arms[hit]==arms[k],nominal_correlation=sim[k,k],
                  best_other_correlation=max(np.delete(sim[k],k)),margin=sim[k,k]-max(np.delete(sim[k],k))))
    save(a,f'fingerprint_matches_R{a.mate}',results)
    save(a,f'fingerprint_correlations_R{a.mate}',allpairs)
def markers(a,r,n,s1,f,genealogy):
    rows=[];summary=[];extra=[]
    wt=list(s1.values())[4].set_index('ensembl_gene_id')
    assert wt.index.is_unique and wt.padj.min()>.01
    for panel,names in PANELS.items():
        ids=[]
        for symbol in names:
            pick=genealogy[genealogy==symbol].index.intersection(f.index).intersection(r.index)
            assert len(pick)==1,(symbol,pick)
            gene=pick[0];ids.append(gene)
            raw=r.loc[gene].values
            rtc=raw*1.e6/r.sum().values
            reads=f.loc[gene].values
            direct=reads*1.e6/f.sum().values
            for i in range(12):
                rows.append(dict(panel=panel,symbol=symbol,id=gene,GSM=f.columns[i],nominal_column=r.columns[i],arm=arms[i],
                              raw_count=raw[i],raw_CPM=rtc[i],prefix_matches=reads[i],prefix_CPM=direct[i]))
            extra.append(dict(panel=panel,gene=symbol,id=gene,WT_matrix_normalized=n.loc[gene].values[:4].mean(),
                  mutant_matrix_normalized=n.loc[gene].values[4:7].mean(),treated_matrix_normalized=n.loc[gene].values[7:].mean(),
                  extra_WT_sheet_baseMean=wt.baseMean.get(gene,np.nan),extra_WT_sheet_log2FC=wt.log2FoldChange.get(gene,np.nan)))
        for i,k in enumerate(f.columns):
            summary.append(dict(panel=panel,GSM=k,column=r.columns[i],arm=arms[i],
                prefix_matches=f.loc[ids,k].sum(),prefix_CPM=f.loc[ids,k].sum()/f[k].sum()*1.e6,
                matrix_CPM=r.loc[ids].iloc[:,i].sum()/r.iloc[:,i].sum()*1.e6))
    save(a,f'marker_support_R{a.mate}',rows)
    save(a,f'marker_panels_R{a.mate}',summary)
    save(a,'alternate_WT_comparison',extra)
def main(a):
    r,n,s1,f,genealogy,ids=retrieve(a)
    metadata(a,r,f,genealogy,ids)
    matching(a,f,r,genealogy)
    markers(a,r,n,s1,f,genealogy)
if __name__=='__main__':main(arguments())
