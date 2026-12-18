"""P57k.2–3. Label checks, age-by-genotype contrasts and spatial signatures."""
from pathlib import Path
import pandas as pd
import numpy as np
from scipy import stats
import gzip,re,sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from audit import verify,FIG6
from neighborhood import design,compare,summary
from spatial_input import reader

f='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE149nnn/GSE149637/'
LATE={
 f+'soft/GSE149637_family.soft.gz':'63db1f621ae568690c0dbc61f8e642347b52242388fd82e85eac28afb506b457',
 f+'suppl/GSE149637_all.tpm.txt.gz':'8004d372f82b7d2ad80f0570e0f99d901fbeffcc1ccd5a95fba18861787191f6',
 'https://pmc-oa-opendata.s3.amazonaws.com/PMC7930053.1/41467_2021_21738_MOESM2_ESM.xlsx':
 '20436d070803467bf33640d061a5e231b03a425f6a652331d8c658bf88d61571'}
TARGET=FIG6+' Ubr4 Eda2r Uchl1 Myog Chrng Ankrd1 Fbxo32 Chrna1 Myh4 Myh2 Acta1 Hprt Rplp0 Ube2b Hat1 Rbbp4 Rbbp7'.split()


def agecheck(folder,out,fetch):
    soft,tpm,book=verify(folder,LATE,fetch)
    v=pd.read_table(tpm,index_col=0)
    assert v.index.is_unique and v.columns.tolist()==re.findall(r'!Sample_title = (.*)',gzip.open(soft,'rt').read())
    assert np.allclose(v.sum(axis=0),1e6)
    groups=['6MWT','6MUBR4KO','24MWT','24MUBR4KO']
    assert v.columns.tolist()==[f'{g}-{j+1}' for g in groups for j in range(4)]
    x,t=pd.read_excel(book,sheet_name=[0,1]).values()
    assert x.shape==(14470,25)and t.shape==(4375,25)and x.Symbol.is_unique
    raw=x.iloc[:,9:].to_numpy(float).reshape(-1,4,4)
    assert np.allclose(raw[:,::-1,:].reshape(-1,16),v.loc[x.Symbol].to_numpy())
    assert (raw>0).all()
    for a,b,r in [(0,1,5),(2,3,7),(1,3,3)]:
        m,n=raw[:,a,:],raw[:,b,:]
        assert np.allclose(np.log2(m.mean(1)/n.mean(1)),x.iloc[:,r])
        assert np.allclose(stats.ttest_ind(m,n,axis=1).pvalue,x.iloc[:,r+1])
    p=t.iloc[:,9:].to_numpy(float).reshape(-1,4,4)
    for a,b,j in [(0,1,6),(2,3,7),(3,1,8)]:
        assert np.allclose(np.log2(p[:,a,:].mean(1)/p[:,b,:].mean(1)),t.iloc[:,j])
    # Young KO difference minus old KO difference. Balanced four-cell design.
    values=raw[:,::-1,:]
    info=[]
    for label,y in [('log+.5',np.log2(values+.5)),('log',np.log2(values)),
                    ('log+1',np.log2(values+1)),('original',values)]:
        avg=y.mean(axis=2)
        six=avg[:,1]-avg[:,0]
        late=avg[:,3]-avg[:,2]
        d=six-late
        var=y.var(2,ddof=1)
        se=np.sqrt(var.mean(axis=1))
        df=3*var.sum(axis=1)**2/(var**2).sum(axis=1)
        pv=2*stats.t.sf(abs(d)/se,12)
        welch=2*stats.t.sf(abs(d)/se,df)
        drop=(4*avg[:,:,None]-y)/3
        omit=d[:,None,None]+(drop-avg[:,:,None])*np.array([-1,1,1,-1])[None,:,None]
        s=pd.DataFrame(dict(symbol=x.Symbol,row=x.index+2,scale=label,effect6=six,effect24=late,
                            difference=d,se=se,p=pv,bh=stats.false_discovery_control(pv),
                            df_welch=df,p_welch=welch,bh_welch=stats.false_discovery_control(welch),
                            omit_min=omit.min(axis=(1,2)),omit_max=omit.max(axis=(1,2))))
        print('BH below .05',label,sum(s.bh<.05),sum(s.bh_welch<.05))
        info.append(s[s.symbol.isin(TARGET)])
    pd.concat(info).to_csv(out/'interaction.csv',index=False,float_format='%.10g')
    print(info[0][info[0].symbol.isin(['Aldh3a1','Sln','Ubr4','Eda2r','Ankrd1','Myog'])].round(4).to_string(index=False))
    g=t[~t.GN.duplicated(False)&t.GN.notna()].set_index('GN')
    protein=pd.DataFrame({'at6':g.iloc[:,5],'at24':g.iloc[:,6],'age':g.iloc[:,7]})
    protein.reindex(TARGET).to_csv(out/'protein.csv',float_format='%.8g')
    return v,protein


def transfer(folder,sections,out,early,late,protein):
    ranks=design(folder,sections,out)
    results=[]
    for name,y in [('first',early.iloc[:,:6]),('shifted_reference',early.iloc[:,[0,1,2,5,6,7]]),
                   ('aligned',early.iloc[:,[0,1,2,6,7,8]]),('young_KO',late.iloc[:,:8]),
                   ('old_KO',late.iloc[:,8:]),('WT_aging',late.iloc[:,[0,1,2,3,8,9,10,11]])]:
        results+=compare(name,np.log2(y+.5),np.arange(y.shape[1])>=y.shape[1]//2,ranks)
    h={}
    for k,x,a,grid in reader(folder):
        if k.startswith(('Old','Young')):
            tmp=pd.Series(np.asarray(a.sum(axis=1)).ravel(),index=x)
            h[k]=tmp[~tmp.index.duplicated(False)]/float(a.sum())*1e6
    age=pd.DataFrame(h).dropna()
    results+=compare('spatial_aging',np.log2(age+.5),age.columns.str.startswith('Old'),ranks)
    summary(results,out,'transfer.csv')
    # Compare global effect ranks only after handling exact names and filtering neither arm on P.
    fc=lambda y:np.log2(y+.5).mean(axis=1)
    pairs=pd.DataFrame(dict(first=fc(early.iloc[:,3:6])-fc(early.iloc[:,:3]),
               shifted=fc(early.iloc[:,5:8])-fc(early.iloc[:,:3]),
               aligned=fc(early.iloc[:,6:9])-fc(early.iloc[:,:3]),
               young=fc(late.iloc[:,4:8])-fc(late.iloc[:,:4]),
               old=fc(late.iloc[:,12:])-fc(late.iloc[:,8:12]),
               aging=fc(late.iloc[:,8:12])-fc(late.iloc[:,:4]))).dropna()
    # Restore the same genes in all comparisons, require detectable pooled expression in each study.
    use=(early.loc[pairs.index].mean(axis=1)>=1)&(late.loc[pairs.index].mean(axis=1)>=1)
    pairs=pairs.loc[use].drop(TARGET,errors='ignore')
    print('Cross-study RNA genes',len(pairs))
    pairs.corr('spearman').to_csv(out/'rank_correlations.csv',float_format='%.9g')
    r=ranks['local'].join(protein,how='inner')
    print('Local ranking vs 2021 unique TMT',len(r),[stats.spearmanr(r['mean'],r[i]).statistic for i in protein])


if __name__=='__main__':
    folder,sections,out=map(Path,sys.argv[1:4])
    out.mkdir(exist_ok=True,parents=True)
    fetch='--fetch' in sys.argv
    early=pd.read_table(verify(folder,fetch=fetch)[3],index_col=0).iloc[:,1:]
    late,protein=agecheck(folder,out,fetch)
    transfer(folder,sections,out,early,late,protein)
