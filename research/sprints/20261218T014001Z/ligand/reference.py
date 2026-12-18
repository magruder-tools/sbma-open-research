"""P60g. Fiber quality and cross-platform checks. No individual values saved."""
from fibers import *
PIN2={
  "GSE23244.series.gz": [
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE23nnn/GSE23244/matrix/GSE23244_series_matrix.txt.gz",
    "e16fb12ddb39709b2eddfbe1895e12c29988b58fc7bc8c27f0c3e1af1f3614cf"
  ],
  "GSE23244.soft.gz": [
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE23nnn/GSE23244/soft/GSE23244_family.soft.gz",
    "dea2d95b3fdd431dc210dd2b3fadf9167e18656aeb8c3a8e673f433aa793aafd"
  ],
  "GSE23244.txt": [
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE23244&targ=gsm&form=text&view=quick",
    "74cb66ba46fe3de637acdc9468983bbe02927ccb956ea87c88693db153cd7c19"
  ],
  "GSE154721.series.gz": [
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE154nnn/GSE154721/matrix/GSE154721_series_matrix.txt.gz",
    "6df5d3d93995ad7dea6ebaac5b2b3ddf459991977410105d3e44e088296c46ef"
  ],
  "GSE154721.soft.gz": [
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE154nnn/GSE154721/soft/GSE154721_family.soft.gz",
    "17b4769204845d62ea724e3bd7cee33b91c03ac0af68e612bf03cf29e868f398"
  ],
  "GSE154721.txt": [
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE154721&targ=gsm&form=text&view=quick",
    "df5e4c11e7b3c5a8f5f30f201c63688d38749247af375509cb1b6038a6c4cf50"
  ],
  "GSE198266.txt": [
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE198266&targ=gsm&form=text&view=quick",
    "fc90bde2c35eb86797adff29217621458a5c01e778b00bff4d06ec4974133266"
  ],
  "GSE198266_preprocessed_data2.xlsx": [
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE198nnn/GSE198266/suppl/GSE198266_preprocessed_data2.xlsx",
    "92c769d5e37b96ab176c30d2a745545274a39a3a21a26e776b4ca27e9db49271"
  ],
  "GSE303861_FPKM_all_samples.csv.gz": [
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE303nnn/GSE303861/suppl/GSE303861_FPKM_all_samples.csv.gz",
    "548be62efe21be128f9e21b8125eca1c054252b2b546d0989812d423b23b1598"
  ]
}


def microarrays(folder):
    for key,col in [('GSE23244','Gene_Symbol'),('GSE154721','GENE_SYMBOL')]:
        a=sheet(folder/(key+'.soft.gz'),'!platform_table_begin','!platform_table_end',usecols=['ID',col])
        x=sheet(folder/(key+'.series.gz'),'!series_matrix_table_begin','!series_matrix_table_end')
        g=(folder/(key+'.txt')).read_text()
        names=re.findall(r'\^SAMPLE = (GSM\d+)',g)
        assert list(x.columns)==names
        if key=='GSE23244':
            assert g.count('Type 2B single myofibre')==10
            assert len(names)==20
            t=np.arange(20)>=10
        else:
            assert re.findall(r'!Sample_title = Pooled_(fast|slow)_type_muscle_fibers',g)==['fast','slow']
            assert x.min().min()>0
            x=np.log2(x)
            t=np.array([False,True])
        x=x.dropna()
        symbol=a[col].reindex(x.index)
        ok=symbol.notna()&symbol.str.match(r'^[A-Za-z0-9_.-]+$')
        y=x.loc[ok].groupby(symbol.loc[ok]).mean()
        yield key,y,t


def bulk(folder):
    w=pd.read_excel(folder/'GSE198266_preprocessed_data2.xlsx',sheet_name='data2',usecols='C,BQ:CN')
    assert len(w)==18795 and len(w.columns)==25
    g=(folder/'GSE198266.txt').read_text()
    tags=re.findall(r'!Sample_title = (soleus|gastrocnemius) of (young|old) (control|exercise) (\d)',g)
    assert len(tags)==24
    labels=[('SOL' if k=='soleus' else 'GAS')+'_'+a[0].upper()+b[0].upper()+'-'+c+'_FPKM'for k,a,b,c in tags]
    assert set(labels)==set(w.columns[1:])
    z=w.iloc[:,1:]
    assert z.min().min()>=0 and z.notna().all().all()
    y=as_symbol(np.log2(z+.5),w.Gene_Symbol)
    for k in ['YC','YE','OC','OE']:
        a=y.loc[:,y.columns.str.contains('_'+k+'-')]
        assert a.shape[1]==6
        yield 'GSE198266_'+k,a,a.columns.str.startswith('SOL')


def quality(folder,cache):
    x=pd.read_table(folder/'GSE244547_readcount.txt.gz',index_col=0)
    sym=mapping(cache).symbol.reindex(x.index)
    z=as_symbol(x,sym)
    metrics=pd.DataFrame({'coverage':x.sum(),'nonzero':(x>0).sum(),
                          'ten_share':x.apply(lambda v:v.nlargest(10).sum())/x.sum()})
    records=[]
    for k in ['CS','CE','ES','EE']:
        values=metrics.loc[metrics.index.str.startswith(k)]
        row={'code':k}
        for field in values.columns:
            row[field+'_min']=values[field].min()
            row[field+'_max']=values[field].max()
        for gene in COREG:row[gene+'_zeros']=(z.loc[gene,values.index]==0).sum()
        records.append(row)
    return z,records

def ref_analysis(folder,cache,out):
    out.mkdir(parents=True,exist_ok=True)
    v=pd.read_table(folder/'GSE303861_count_all_samples.txt.gz',index_col=0).iloc[:,1:]
    a=pd.read_csv(folder/'GSE303861_FPKM_all_samples.csv.gz',index_col=0).iloc[:,1:]
    assert a.index.equals(v.index) and len(a)==13825 and v.min().min()>0
    for j in [0,2]:
        diff=a.iloc[:,j+1]-a.iloc[:,j]
        rho=spearmanr(diff,np.log2(v.iloc[:,j+1]/v.iloc[:,j])).statistic
        print('second file check',rho,diff['Eda2r'])
        assert rho>.95
    z,records=quality(folder,cache)
    pd.DataFrame(records).to_csv(out/'depth.csv',index=False,float_format='%.9g')
    r=rank(folder,cache,out)['cpm100']
    ma=[];sa=[];qna=[];library=[]
    for key,y,t in chain(microarrays(folder),bulk(folder),tissues(folder,cache)):
        print(key,y.shape,flush=True)
        d=effect_vector(y,t)
        print(d.reindex(['Myh7','Myh4','Tnni1','Tnni2','Sln']+COREG).round(3).to_dict(),flush=True)
        assert d.get('Myh7',1)>0 and d.get('Myh4',-1)<0
        m,s=summarize(key,y,t,r)
        ma.append(m);sa+=s
        if not key.startswith('fiber_') or not key.endswith('CPM'):continue
        cols=y.columns
        nz=z.loc[:,cols]
        direct=y.loc[COREG].mean(axis=0)
        total=(nz>0).sum()
        for thresh in [1,5,20]:
            # Restrict both tails to genes observed throughout these six libraries.
            veto=nz.index[nz.min(axis=1)<thresh]
            if min(r.drop(veto,errors='ignore').side.value_counts().reindex([-1,1],fill_value=0))<3:continue
            _,s=summarize(key,y,t,r,{'min_'+str(thresh):veto})
            sa+=s
        for method,y2 in [('cpm',y),('median',np.log2(nz.div(log_factors(nz),axis=1)+1))]:
            for label,signal in [('expression',y2),('detected',nz.gt(0).astype(float))]:
                v=signal.loc[COREG].mean(axis=0)
                bkg=signal.loc[signal.index.intersection(r.index)].mean(axis=0)
                # Use a per-sample background at genes of similar abundance and detection.
                a=y2.mean(axis=1)
                count=(nz>0).sum(axis=1)
                arm=[]
                for g in COREG:
                    choices=(a-a[g]).abs().loc[count==count[g]].drop(COREG,errors='ignore')
                    use=choices.nsmallest(100).index
                    assert len(use)==100
                    arm.append(signal.loc[g]-signal.loc[use].mean(axis=0))
                h=pd.concat(arm,axis=1).mean(axis=1)
                for which,b in [('four',v),('middle',bkg),('detection_matched',h)]:
                    obs,p,n,mn,mx=evaluate(b.to_numpy(),t)
                    qna.append([key,method,label,which,obs,p,mn,mx,spearmanr(b,total).statistic])
        # Closest libraries in detected-gene counts. A descriptive single pair only.
        i,j=min(((i,j)for i in cols[t]for j in cols[~t]),key=lambda v:abs(total[v[0]]-total[v[1]]))
        library.append([key,int(total[i]),int(total[j]),direct[i]-direct[j]])
    for name,table,fields in [('background',qna,'contrast method target test effect perm omit_min omit_max rho'),
                              ('nearby',library,'contrast slow_nonzero fast_nonzero four_difference')]:
        pd.DataFrame(table,columns=fields.split()).to_csv(out/(name+'.csv'),index=False,float_format='%.9g')
    pd.DataFrame(ma).to_csv(out/'reference_markers.csv',index=False,float_format='%.9g')
    pd.DataFrame(sa).to_csv(out/'reference_response.csv',index=False,float_format='%.9g')


if __name__=='__main__':
    folder,cache,out=map(Path,sys.argv[1:4])
    check(folder,{**INPUT,**PIN,**PIN2},'--fetch' in sys.argv)
    ref_analysis(folder,cache,out)
