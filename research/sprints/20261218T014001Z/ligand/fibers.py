"""P60g. Challenge the muscle response with independent fiber contrasts."""
from probe import *
PIN={
  "GSE244547.txt": [
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE244547&targ=gsm&form=text&view=quick",
    "1a150d551ef171c7db4ee3a0a3fc8a255d5a05a1517e0b6d6f5b3138fee80d02"
  ],
  "GSE244547_readcount.txt.gz": [
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE244nnn/GSE244547/suppl/GSE244547_readcount.txt.gz",
    "bf7dbc9c92fb49ce36db5784371643cffea1777d84d85d12958c88fc3158d165"
  ],
  "GSE244547_fpkm_genename.txt.gz": [
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE244nnn/GSE244547/suppl/GSE244547_fpkm_genename.txt.gz",
    "71c8602f416c856d435bbab0f92de0f465b2f1c889174e0a3739b2ce4812f169"
  ],
  "GSE287451.txt": [
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE287451&targ=gsm&form=text&view=quick",
    "8ea45be514ba18e21f01770d31e08d3013160583a59c0dceb45d092c11aa719e"
  ],
  "GSE287451_gene_tpm_matrix.txt.gz": [
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE287nnn/GSE287451/suppl/GSE287451_gene_tpm_matrix.txt.gz",
    "13ae34b101197629467cbef49d88d000b05278d455f032b6c8331aa73ecf2469"
  ],
  "GSE303861.txt": [
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE303861&targ=gsm&form=text&view=quick",
    "bb96c21f8f33643ac3a43f4f56d0244b6e235eac66e021a00b61b4ba84fc978c"
  ],
  "GSE303861_count_all_samples.txt.gz": [
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE303nnn/GSE303861/suppl/GSE303861_count_all_samples.txt.gz",
    "e73e600bdc1c2747389b449e402a772ac5f8a9ae7d7824feda98b2ff4f36505e"
  ],
  "GSE62812.txt": [
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE62812&targ=gsm&form=text&view=quick",
    "d06f505b7a6a4405247ab68ae48f1c2d9e9da90b6739c5dedef37d91029588ea"
  ],
  "GSE62812.series.gz": [
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE62nnn/GSE62812/matrix/GSE62812_series_matrix.txt.gz",
    "53df462c30f81c2a960ee62480be057c2d1df2e39db60e2cad6780c34c1e1eca"
  ],
  "GPL6885.annot.gz": [
    "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6885/annot/GPL6885.annot.gz",
    "f67e9ba9a315e07cb38d6ca41c41fdaea75a8654fe7edc8624d16bfe5e116151"
  ],
  "series62812.soft.gz": [
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE62nnn/GSE62812/soft/GSE62812_family.soft.gz",
    "ec1f69e66a397e7e7084fcb733bd121972c4eab18919359701d2ae60d0be0884"
  ]
}


def tissues(folder,cache):
    m=mapping(cache)
    z=pd.read_table(folder/'GSE244547_readcount.txt.gz',index_col=0)
    g=(folder/'GSE244547.txt').read_text()
    names=re.findall(r'!Sample_title = type (I|IIb) myofibers, (untrained|trained)_([1-3])',g)
    tags=re.findall(r'!Sample_description = ([CE][SE]_[1-3])\n',g)
    assert len(names)==len(tags)==len(z.columns)==12
    assert tags==[('C' if b=='untrained' else 'E')+('S' if a=='I' else 'E')+'_'+c for a,b,c in names]
    assert set(z.columns)==set(tags)
    y=as_symbol(np.log2(cpm(z)+.5),m.symbol.reindex(z.index))
    f=pd.read_table(folder/'GSE244547_fpkm_genename.txt.gz',index_col=0)
    w=as_symbol(np.log2(f[z.columns]+.5),f.gene_name)
    for scale,v in [('CPM',y),('FPKM',w)]:
        for k in ['C','E']:
            a=v.loc[:,v.columns.str.startswith(k)]
            mask=a.columns.str.startswith(k+'S')
            chk=a.loc[['Myh7','Tnni1','Tnnc1','Myh4','Tnni2']]
            assert (chk.iloc[:3,mask].min(axis=1)>chk.iloc[:3,~mask].max(axis=1)).all()
            assert (chk.iloc[3:,~mask].min(axis=1)>chk.iloc[3:,mask].max(axis=1)).all()
            yield 'fiber_'+k+'_'+scale,a,mask
    z=pd.read_table(folder/'GSE287451_gene_tpm_matrix.txt.gz',index_col=0)
    g=(folder/'GSE287451.txt').read_text()
    tags=re.findall(r'!Sample_description = Library name: (\S+)',g)
    assert len(tags)==86 and set(tags)==set(z.columns)
    y=as_symbol(np.log2(z+.5),m.symbol.reindex(z.index))
    for age in ['3m','24m']:
        q=y.loc[:,y.columns.str.startswith((age+'_SOL_',age+'_EDL_'))]
        mask=q.columns.str.startswith(age+'_SOL_')
        assert sum(mask)==sum(~mask)==4
        yield 'muscle_'+age,q,mask


def sheet(path,head,end,**kw):
    t=gzip.decompress(path.read_bytes()).decode(errors='replace')
    u=t.split(head,1)[1].split(end,1)[0]
    return pd.read_table(io.StringIO(u.strip()),index_col=0,low_memory=False,**kw)


def surgery(folder):
    g=(folder/'GSE62812.txt').read_text()
    assert re.findall(r'!Sample_title = (GA[dc]\d)',g)==['GA'+k+str(j) for k in 'dc' for j in range(1,4)]
    gsms=re.findall(r'\^SAMPLE = (GSM\d+)',g)
    t=sheet(folder/'GSE62812.series.gz','!series_matrix_table_begin','!series_matrix_table_end')
    assert list(t.columns)==gsms and t.min().min()>0
    assert re.findall(r'!Sample_description = barcode: 8090936087_(\w)',g)==list('DEFABC')
    for source,field in [('GPL6885.annot.gz','Gene symbol'),('series62812.soft.gz','Symbol')]:
        a=sheet(folder/source,'!platform_table_begin','!platform_table_end',usecols=['ID',field])
        x=a[field].reindex(t.index)
        ok=x.notna()&x.str.match(r'^[A-Za-z0-9_.-]+$')
        y=np.log2(t[ok]).groupby(x[ok]).mean()
        yield 'array_'+field.split()[0],y,np.arange(6)<3
    z=pd.read_table(folder/'GSE303861_count_all_samples.txt.gz',index_col=0).iloc[:,1:]
    assert list(z.columns)==[k+'_Read_Count' for k in ['ws','wd','ks','kd']]
    assert re.findall(r'!Sample_title = (\S+)',(folder/'GSE303861.txt').read_text())==['WT_Sham','WT_Den','FGF21KO_Sham','FGF21KO_Den']
    y=as_symbol(np.log2(cpm(z)+.5),pd.Series(z.index,index=z.index))
    for i,arm in enumerate(['WT','KO']):
        yield 'fgf21_'+arm,y.iloc[:,2*i:2*i+2],np.array([False,True])

def effect_vector(y,t):
    return y.loc[:,t].mean(axis=1)-y.loc[:,~t].mean(axis=1)


def summarize(key,y,t,r,filters=None,phase='challenge'):
    assert y.index.is_unique and np.isfinite(y.to_numpy()).all()
    t=np.asarray(t,dtype=bool)
    d=effect_vector(y,t)
    direct=d.reindex(COREG)
    bounds={'four':direct.mean() if not direct.isna().any() else np.nan,
            'genes':len(y),'exposed':sum(t),'reference':sum(~t)}
    fields=list(dict.fromkeys(COREG+['Myh7','Myh4','Mymx','Chrng','Runx1','Sln','Uchl1','Eda','Tnfrsf12a','Tnfsf12','Cxcl10','Fbxo32','Trim63','Scn5a','Myh3']))
    meta=dict(contrast=key,phase=phase,**bounds,**d.reindex(fields).to_dict())
    records=[]
    for label,veto in (filters or {'all':[]}).items():
        v=r.drop(veto,errors='ignore')
        u=v.loc[v.index.intersection(d.index)]
        ah=d.loc[u.index[u.side==1]]
        al=d.loc[u.index[u.side==-1]]
        result=dict(contrast=key,phase=phase,restriction=label,eligible=len(u),
                    high_n=len(ah),low_n=len(al),raw=ah.mean()-al.mean())
        q,h,l=score(y,v)
        z=d.loc[q.index]
        mid=q.side==0
        b=z[mid].groupby(q.stratum[mid]).mean()
        resid=z-q.stratum.map(b)
        assert resid.notna().all()
        g=resid[q.side==1];a=resid[q.side==-1]
        assert min(len(g),len(a))>0
        result.update(n_up=len(g),n_down=len(a),up=g.mean(),down=a.mean(),
                      matched=g.mean()-a.mean(),med=g.median()-a.median(),
                      pos_up=(g>0).mean(),pos_down=(a>0).mean())
        for side,arm in [('high',ah),('low',al)]:
            result[side+'_median']=arm.median()
            result[side+'_positive']=(arm>0).mean()
        # Remove the largest absolute gene changes within each arm, outcome-dependent stress test.
        for j in [5,10,20]:
            def trimmed(x):
                return x.drop(x.abs().nlargest(int(np.ceil(len(x)*j/100))).index).mean()
            result['raw_trim'+str(j)]=trimmed(ah)-trimmed(al)
            result['matched_trim'+str(j)]=trimmed(g)-trimmed(a)
        assert np.isclose(result['matched'],(h-l)[t].mean()-(h-l)[~t].mean())
        records.append(result)
    return meta,records


def muscle_data(folder,cache,out):
    out.mkdir(exist_ok=True,parents=True)
    r=rank(folder,cache,out)['cpm100']
    a=list(tissues(folder,cache))
    refs=pd.DataFrame({n:effect_vector(y,t) for n,y,t in a})
    ids=['fiber_C_CPM','muscle_3m']
    f=refs[ids[0]];b=refs[ids[1]]
    hold=refs.reindex(r.index)
    masks={'all':[],'fiber':f[f.abs()>=1].index,'bulk':b[b.abs()>=1].index,
           'either':refs.loc[(f.abs()>=1)|(b.abs()>=1)].index,
           'common':refs.loc[(f.abs()>=1)&(b.abs()>=1)&(f*b>0)].index,
           'stable':hold.index[~(hold[ids].abs()<1).all(axis=1)],
           'all_six':hold.index[~(hold.abs()<1).all(axis=1)]}
    sr=[];ms=[]
    for n,y,t in chain(a,surgery(folder)):
        m,rr=summarize(n,normalize_alias(y),t,r)
        ms.append(m);sr+=rr
    tags=['TWEAK12','TNF72','injury_AL','injury_IF','C2C12_97Q','ar52','ar26','ar5_',
          'bac15','bac26','dn21','dn14','day','surgery14','AR100Q','cachexia_','ar45_','bmp_']
    for n,y,t,*_ in chain(additional(folder,cache),datasets(cache)):
        if not n.startswith(tuple(tags)):continue
        print(n,flush=True)
        m,rr=summarize(n,normalize_alias(y),t,r,masks,'restriction')
        ms.append(m);sr+=rr
    pd.DataFrame(sr).to_csv(out/'fibers.csv',index=False,float_format='%.9g')
    pd.DataFrame(ms).to_csv(out/'fiber_markers.csv',index=False,float_format='%.9g')


if __name__=='__main__':
    path,cache,out=map(Path,sys.argv[1:4])
    check(path,{**INPUT,**CYT,**sources(),**PIN},'--fetch' in sys.argv)
    muscle_data(path,cache,out)
