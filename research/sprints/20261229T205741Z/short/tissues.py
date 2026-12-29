"""One public locus across GTEx releases. Aggregate tables only.
No use of individual genotypes, traits, donor linking or inference about patients.
"""
from identity import *
import json
from collections import Counter
LOCI={'incoming':(67546763,67568835),'plus3':(67546763,67568838),
      'outgoing':(67569023,67643255),'direct':(67546763,67643255),'next':(67643408,67686009)}
TISSUES=['Muscle - Skeletal','Heart - Left Ventricle','Heart - Atrial Appendage','Prostate',
         'Brain - Spinal cord (cervical c-1)']
def read(f,i):
    v=pd.read_csv(f[f'v{i}.tsv'],sep='\t',index_col='rail_id',keep_default_na=False,
                  usecols=lambda c:c in ['rail_id','SMTSD','SAMPID','Run','run_acc']).rename(columns={'run_acc':'Run'})
    assert v.index.is_unique and len(v)==(9662 if i==1 else 19214)
    data=pd.concat([pd.read_csv(f[k],sep='\t') for k in ['snap.txt' if i==1 else 'snapR3.txt',f'adjacent{i}.txt']])
    for name,(s,e) in LOCI.items():
        r=data[(data.start==s)&(data.end==e)&(data.chromosome=='chrX')&(data.strand=='+')]
        assert len(r)==1
        t=r.iloc[0]
        assert t.left_motif.upper()=='GT' and t.right_motif.upper()=='AG'
        d={int(p.split(':')[0]):int(p.split(':')[1]) for p in t.samples.split(',') if p}
        assert set(d)<=set(v.index) and len(d)==t.samples_count and sum(d.values())==t.coverage_sum
        v[name]=pd.Series(d).reindex(v.index,fill_value=0)
    v['any_in']=v.incoming+v.plus3
    v['both']=np.minimum(v.any_in,v.outgoing)
    return v
def summarize(a,b,out):
    total=[];matched=[];info=[]
    for i,z in enumerate([a,b],start=1):
        for tissue,t in [('ALL',z),*z.groupby('SMTSD')]:
            if len(t)<10:continue
            for k in [*LOCI,'any_in','both']:
                u=t[k]
                total.append(dict(compilation=i,tissue=tissue,junction=k,n_libraries=len(t),support=u.sum(),maximum=u.max(),
                         pos=(u>0).sum(),two=(u>=2).sum(),five=(u>=5).sum(),median=u.median()))
    for key in ['SAMPID','Run']:
        def select(z):
            v=z[key]
            ok=v.str.fullmatch(r'GTEX-.+' if key=='SAMPID' else r'[EDS]RR\d+')
            return z[ok&~v.duplicated(keep=False)].set_index(key)
        x,y=select(a),select(b)
        j=x.join(y,lsuffix='_1',rsuffix='_2',how='inner',validate='one_to_one')
        other='Run' if key=='SAMPID' else 'SAMPID'
        same=j.SMTSD_1==j.SMTSD_2
        info.append(dict(key=key,usable1=len(x),usable2=len(y),shared=len(j),same_tissue=same.sum(),
                         same_other_id=(j[other+'_1']==j[other+'_2']).sum(),
                         matched_muscle_other_equal=(j.loc[j.SMTSD_1==TISSUES[0],other+'_1']==j.loc[j.SMTSD_1==TISSUES[0],other+'_2']).sum()))
        for tissue in ['ALL_SAME_TISSUE',*TISSUES]:
            t=j.loc[same] if tissue=='ALL_SAME_TISSUE' else j.loc[same&(j.SMTSD_1==tissue)]
            for k in [*LOCI,'any_in','both']:
                l=t[k+'_1'];r=t[k+'_2']
                for cut in (1,2,5):
                    a1=l>=cut;a2=r>=cut
                    matched.append(dict(key=key,tissue=tissue,junction=k,min_reads=cut,n=len(t),pos1=a1.sum(),pos2=a2.sum(),
                               yes_yes=(a1&a2).sum(),yes_no=(a1&~a2).sum(),no_yes=(~a1&a2).sum(),no_no=(~a1&~a2).sum(),
                               support1=l.sum(),support2=r.sum(),same_count_positive=((l==r)&a1).sum()))
    write(out,'junctions',total);write(out,'matched',matched);write(out,'linkage',info)
def gtex(f,out):
    sums=[]
    for ver in [8,10]:
        rows={}
        for typ in ['J','Tr']:
            d=json.loads(f['gtex'+typ+str(ver)+'.json'].read_text())
            assert d['paging_info']['numberOfPages']==1
            for v in d['data']:
                assert v['geneSymbol']=='AR' and v['datasetId']=='gtex_v'+str(ver)
                k=v['tissueSiteDetailId']
                r=rows.setdefault(k,dict(release=ver,tissue=k))
                if typ=='J':
                    assert v['unit']=='read count'
                    pos=tuple(map(int,re.findall(r'\d+',v['junctionId'])))
                    for name,coord in LOCI.items():
                        if pos==coord:
                            assert name not in r
                            r[name]=v['median']
                else:
                    assert v['unit']=='TPM'
                    t=v['transcriptId']
                    if t.startswith('ENST00000396043.'):
                        assert 'transcript' not in r
                        r.update(transcript=t,median_TPM=v['median'])
        assert len(rows)==54 and all('outgoing' in r and 'transcript' in r for r in rows.values())
        sums+=list(rows.values())
    write(out,'portal',sorted(sums,key=lambda x:(x['release'],x['tissue'])))
def longread(f,out):
    exons=defaultdict(list)
    with gzip.open(f['flair_filter_transcripts.gtf.gz'],'rt') as fp:
        for l in fp:
            if not l.startswith('chrX\t'):continue
            r=l.split('\t')
            if r[2]!='exon' or r[6]!='+' or not (67540000<=int(r[3])<=67740000):continue
            key=re.search(r'transcript_id "([^"]+)"',r[8])[1]
            exons[key].append((int(r[3]),int(r[4])))
    assert set(exons)=={'ENST00000396043.2','ENST00000374690.8'}
    diag=[]
    for k,v in sorted(exons.items()):
        e=sorted(v)
        introns=[(l[1]+1,r[0]-1) for l,r in zip(e,e[1:])]
        diag.append(dict(transcript=k,exons=len(e),first=e[0][0],last=e[-1][1],
                        **{n:(q in introns) for n,q in LOCI.items()}))
    write(out,'long_models',diag)
    results=[];arr={}
    for typ in ['flair_filter','gencode']:
        with gzip.open(f['quantification_'+typ+'.counts.txt.gz'],'rt') as g:
            h=next(g).rstrip('\r\n').split('\t')[1:]
            assert len(h)==len(set(h))==92
            for l in g:
                if not l.startswith(('ENST00000396043.','ENST00000374690.')):continue
                row=l.rstrip().split('\t')
                k=row[0].split('_')[0]
                assert k in exons and (typ,k) not in arr
                t=pd.Series(np.array(row[1:],float),index=h).sort_index()
                assert (t>=0).all()
                arr[typ,k]=t
    for k in sorted(exons):
        a,b=arr['flair_filter',k],arr['gencode',k]
        assert a.index.equals(b.index)
        results.append(dict(transcript=k,n=len(a),FLAIR_count=a.sum(),GENCODE_count=b.sum(),
                        FLAIR_positive=(a>0).sum(),GENCODE_positive=(b>0).sum(),
                        both_positive=((a>0)&(b>0)).sum(),both_ge2=((a>=2)&(b>=2)).sum(),
                        FLAIR_max=a.max(),GENCODE_max=b.max()))
    write(out,'long_assignments',results)
def run(folder,out):
    f=data(folder,{'ann','metadata'})
    summarize(read(f,1),read(f,2),out)
    gtex(f,out);longread(f,out)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable checks')
    run(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else HERE/'results')
