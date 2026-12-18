"""P61a,b. RNA direction and pump-referenced changes across mouse tissues.
Use existing crosswalk and sample audits. No cross-study pooling.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'ligand'))
from maturation import *
from reference import bulk,PIN,PIN2,tissues,surgery
GEO={
  "GSE58669.txt": [
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE58669&targ=gsm&form=text&view=quick",
    "6b7093dcec92a7df4ab49bc3a7253909ac8f88c80d0a66beb5ca5ce8125728b6"
  ],
  "GSE58669_RAW.tar": [
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE58nnn/GSE58669/suppl/GSE58669_RAW.tar",
    "cd33c39165b8fd02cee529c1e01cfd16eec10b88bc8446647e86b39e86180287"
  ],
  "GSE111573.txt": [
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111573&targ=gsm&form=text&view=quick",
    "305662a3fa86df9de619f532927d03d69cb190b94af42f26bdd8898f344339df"
  ],
  "GSE111573_RNA-Muscle.xlsx": [
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE111nnn/GSE111573/suppl/GSE111573_RNA-Muscle.xlsx",
    "589f59b049b6902ce21e838a09edc2e779acd0f3028ca08c49673176d64168cd"
  ]
}
GENES='Sln Atp2a1 Atp2a2 Pln Dmpk Ryr1 Cacna1s Casq1 Casq2 Pvalb Ppargc1a Ppard Myh1 Myh2 Myh3 Myh4 Myh7 Myh8 Tnnc1 Tnnc2 Tnni1 Tnni2 Chrng Scn5a Myog Eda2r Uchl1 Ankrd1 Atp1a1 Ckm Ttn Acta1 Hprt Gapdh Ppia Krt14 Krt5 Pdgfra'.split()


def soleus(folder):
    g=(folder/'GSE58669.txt').read_text()
    ids=re.findall(r'\^SAMPLE = (GSM\d+)',g)
    names=re.findall(r'!Sample_title = Sample (\d+): (.+)',g)
    assert [t for j,t in names]==['WTSolInn','WTSolDen','Dach2-/-/Hdac9-/-SolDen']*2
    assert re.findall(r'!Sample_treatment_protocol_ch1 = (.+)',g)==['Innervated','Denervated for 3 days','Denervated for 3 days']*2
    cols=[];raw=[]
    with tarfile.open(folder/'GSE58669_RAW.tar')as f:
        assert len(f.getnames())==len(ids)==6
        for j,(k,(b,_))in enumerate(zip(ids,names)):
            file=k+'_Sample_'+b+'_FPKM.txt.gz'
            assert '/'+file in g
            with gzip.GzipFile(fileobj=f.extractfile(file))as h:t=pd.read_table(h)
            tag=['WTInn','WTDen','X2xKODen'][j%3]+'_'+str(j//3)
            assert t.columns[2]=='FPKM_'+tag and t.columns[4].startswith('RawFrags_')
            u=t.drop_duplicates()
            print(tag,'rows',len(t),len(u),'multiplicity',t.value_counts().value_counts().head(4).to_dict(),flush=True)
            u=u.loc[u.gene_short_name.notna()&~u.gene_short_name.duplicated(False)].set_index('gene_short_name')
            assert all(x in u.index for x in ['Sln','Atp2a1','Atp2a2'])
            cols.append(u.iloc[:,1].rename(tag))
            raw.append(u.iloc[:,3].rename(tag))
    for k,v in [('FPKM',cols),('frags',raw)]:
        z=pd.concat(v,axis=1,join='inner')
        assert z.notna().all().all()
        for b in [0,1]:
            sub=[b,b+1,b+3,b+4]
            y=z.iloc[:,sub]
            yield 'soleus_WT' if b==0 else 'soleus_dko_v_den',np.log2(y+.5),np.array([0,1,0,1],bool),False,k


def tibialis(folder,cache):
    g=(folder/'GSE111573.txt').read_text()
    labels=[f'{s}-{geno}-rep{j}'for geno in ['WT','dKO']for j in [1,2,3] for s in ['Innerv','Denerv']]
    assert sorted(re.findall(r'!Sample_title = RNA-Muscle-(\S+)',g))==sorted(labels)
    assert g.count('48 hours post-denervation')==12
    t=pd.read_excel(folder/'GSE111573_RNA-Muscle.xlsx',sheet_name='RNA-Muscle',usecols='A:AP',index_col=0)
    assert t.index.is_unique and t.columns[36]=='Gene name'
    assert t.columns[:12].to_list()==[v+' (raw read counts)'for v in labels]
    assert t.columns[12:24].to_list()==[v+' (normalized)'for v in labels]
    assert t.columns[24:36].to_list()==[v+' (normalized and divided par gene length in kb)'for v in labels]
    ann=mapping(cache).symbol.reindex(t.index)
    for key in ['Sln','Atp2a1','Atp2a2']:
        hit=t.index[t['Gene name']==key]
        assert len(hit)==1 and ann.loc[hit[0]]==key
        print('RNA-Muscle',key,'row',t.index.get_loc(hit[0])+2,flush=True)
    for how,z in [('CPM',cpm(t.iloc[:,:12])),('normalized',t.iloc[:,12:24]),('perkb',t.iloc[:,24:36])]:
        assert z.notna().all().all() and z.min().min()>=0
        y=as_symbol(np.log2(z+.5),t['Gene name'])
        for j,key in enumerate(['WT','dKO']):
            yield 'TA48_'+key,y.iloc[:,6*j:6*(j+1)],np.arange(6)%2==1,True,how


def collect(folder,cache,stage):
    if stage in ('new','all'):
        yield from soleus(folder)
        yield from tibialis(folder,cache)
        for name,y,t in whisker(folder,transcript_map(folder),mapping(cache)):
            yield name,y,t,True,'TPM'
    if stage in ('extra','all'):
        for name,y,t in chain(tissues(folder,cache),bulk(folder),surgery(folder)):
            yield name,y,t,False,('intensity' if name.startswith('array')else 'abundance')
    if stage in ('transfer','all'):
        for name,y,t,paired,unlinked,how in datasets(cache):
            yield name,y,t,paired,how


def analyze(folder,cache,out,stage):
    out.mkdir(parents=True,exist_ok=True)
    results=[];effects=[]
    for name,y,t,paired,how in collect(folder,cache,stage):
        present=y.index.intersection(GENES)
        t=np.array(t,bool)
        def effect(z):
            u=z[t];v=z[~t]
            mean=u.mean()-v.mean()
            if paired:
                assert len(u)==len(v)
                d=u-v
                return [mean,min(d),max(d),sum(d>0),len(d)]
            d=(u[:,None]-v).ravel()
            return [mean,min(d),max(d),sum(d>0),len(d)]
        meta=[name,how,sum(t),sum(~t),paired]
        for gene in present:
            x=y.loc[gene].to_numpy(float)
            effects.append([*meta,gene,np.mean(x[~t]),np.mean(x[t]),*effect(x)])
        if not {'Sln','Atp2a1','Atp2a2'}<=set(present):
            print(name,how,'missing',{'Sln','Atp2a1','Atp2a2'}-set(present),flush=True)
            continue
        v=y.loc[['Sln','Atp2a1','Atp2a2']].values
        # The transferred data use log2(value + .5). m.unit averages where applicable.
        raw=2**v if how=='intensity' else np.maximum(0,2**v-.5)
        for pc in ([0] if how=='intensity' else [0,.05,.5,1]):
            a,b,c=raw
            for what,d in [('unscaled',np.ones(len(a))),('pump1',b),('pump2',c),('both',b+c)]:
                if pc==0 and (a.min()<=1.e-10 or d.min()<=1.e-10):continue
                score=np.log2(a+pc)-(np.log2(d+pc)if what!='unscaled'else 0)
                results.append([*meta,what,pc,np.mean(score[~t]),np.mean(score[t]),*effect(score)])
        print(name,how,'log means',np.round(v[:,~t].mean(axis=1),2),'change',np.round(v[:,t].mean(axis=1)-v[:,~t].mean(axis=1),3),flush=True)
    cols='reference exposed delta minimum maximum positive comparisons'
    head='contrast method n_case n_reference paired'
    for label,v,fields in [('ratios',results,'marker offset'),('genes',effects,'gene')]:
        d=pd.DataFrame(v,columns=(head+' '+fields+' '+cols).split())
        d.to_csv(out/(stage+'_'+label+'.csv'),index=False,float_format='%.10g')


if __name__=='__main__':
    folder,cache,out=map(Path,sys.argv[1:4]);stage=sys.argv[4]
    pins={**GEO,**{k:v for k,v in PH.items() if k.startswith(('Mus_', 'GSE121590'))}}
    if stage in ('extra','all'):pins.update({**PIN,**PIN2})
    check(folder,pins,'--fetch' in sys.argv)
    analyze(folder,cache,out,stage)
