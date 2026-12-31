"""Adult, neonatal and P8 normal spinal-level contrasts for a tissue composition check."""
from pathlib import Path
import re,sys
import pandas as pd
import numpy as np
from scipy.stats import spearmanr
from itertools import combinations
from source import checked,save,sources
from related import prior_checked,metadata
from axis import allsamples,preprocessing,categories
HOX=re.compile(r'Hox[abcd]([1-9]|1[0-3])$')
REG=['P8_B','P8_L_reverse','adult','V2a_neg','V2a_pos']
def contrasts(folder,geneinfo,records,counts):
    # Retain one-to-one current Entrez ID to official symbol only.
    genes=pd.read_table(prior_checked(geneinfo,'Mus_musculus.gene_info.gz'),usecols=['GeneID','Symbol'],keep_default_na=False)
    ok=~genes.GeneID.duplicated(keep=False)&~genes.Symbol.duplicated(keep=False)&~genes.Symbol.isin(['','-'])
    g=genes[ok].set_index('GeneID').Symbol
    meta=metadata(folder,'GSE174709')
    a=meta[(meta.Stage=='P8')&(meta.genotype=='Wildtype')].copy()
    assert len(a)==9 and a['spinal cord region'].value_counts().to_dict()==dict(Brachial=3,Thoracic=3,Lumbar=3)
    records.extend(dict(series='GSE174709',gsm=r.gsm,title=r.title,level=r['spinal cord region'],age=r.Stage,group='WT')
                   for _,r in a.iterrows())
    for key,where,sign in [('P8_B','Brachial',1),('P8_L_reverse','Lumbar',-1),('P8_T','Thoracic',1)]:
        fn,=[r['file'] for r in sources('maturation') if r['file'].startswith('GSE174709_DESeq2_Differential_expression_'+where+'_vs_')]
        z=pd.read_table(checked(folder,fn),index_col=0)
        assert z.index.is_unique
        t=z[z.index.isin(g.index)].copy()
        t.index=t.index.map(g)
        counts.append(dict(reference=key,rows=len(z),unique_symbol=len(t),finite_effects=t['log2(FC)'].notna().sum()))
        yield key,pd.DataFrame(dict(log2=sign*t['log2(FC)'],base=t['Base mean'],se=t.StdErr,padj=t['P-adj']))
    series='GSE135539'
    wt=metadata(folder,series)
    wt=wt[(wt['genotype']=='Wild Type')&(wt['treatment']=='none')]
    assert len(wt)==10 and wt['sequencing batch'].tolist()==['Batch 1']*8+['Batch 2']*2
    a=pd.read_csv(checked(folder,series+'_gene_counts.csv.gz'),index_col=0)
    sel=[]
    for i,r in wt.iterrows():
        m=re.fullmatch('Sample ([0-9]+): wt control ([0-9]+) (cervical|lumbar)',r.title)
        col,num,level=m.groups()
        assert int(col)==i+1 and level in r.tissue
        records.append(dict(series=series,gsm=r.gsm,title=r.title,level=level,age='day '+r['age euthanized (days)'],
                           group='WT '+r['sequencing batch'],pair=num,column='Sample_'+col))
        sel.append('Sample_'+col)
    z=pd.DataFrame(records[-10:])
    assert z.pair.nunique()==5 and z.groupby('pair').age.nunique().eq(1).all()
    assert z.pair.iloc[0::2].tolist()==z.pair.iloc[1::2].tolist() and z.level.tolist()==['cervical','lumbar']*5
    yield from scales('adult',a[sel[::2]+sel[1::2]],counts)
    series='GSE108775'
    meta=metadata(folder,series)
    a=pd.read_table(checked(folder,series+'_rawGeneCounts.txt.gz'),index_col=0)
    assert len(meta)==a.shape[1]==12
    for sign,word in [('-','neg'),('+','pos')]:
        sel=[]
        for level,letter in [('cervical','C'),('lumbar','L')]:
            for col in a:
                if f'_{letter}_tom_{word}_' not in col:continue
                age=col[:2]
                rows=meta[meta.title.str.startswith('V2a'+sign+' '+level+' rep ') & meta.age.eq(age)]
                # GEO age pattern varies by fraction. Count suffixes use P1=1, P0=2,3.
                assert len(rows)==(1 if age=='P1' else 2)
                sel.append(col)
                records.append(dict(series=series,level=level,age=age,group='V2a'+sign,
                         column=col,candidate_meta='|'.join(rows.gsm),candidate_titles='|'.join(rows.title)))
        assert len(sel)==6 and [s[:2] for s in sel]==['P0','P0','P1']*2
        yield from scales('V2a_'+word,a[sel],counts)

def scales(name,x,counts):
    mask=~x.index.duplicated(keep=False)&x.index.notna()&~x.index.isin(['-',''])
    d=x.loc[mask].astype(float)
    assert d.notna().all().all() and d.min().min()>=0
    counts.append(dict(reference=name,rows=len(x),unique_symbol=len(d),finite_effects=len(d)))
    half=len(d.columns)//2
    for method in ['ratio','depth','sensitivity']:
        q=d.loc[(d>0).all(axis=1)]
        l=np.log(q)
        factor=np.exp(l.sub(l.mean(1),axis=0).median()) if method!='depth' else d.sum()
        factor=factor/np.exp(np.log(factor).mean())
        n=d/factor
        u=np.log2(n+(.5 if method!='sensitivity' else 1))
        dif=u.iloc[:,:half].to_numpy()-u.iloc[:,half:].to_numpy()
        key=name if method=='ratio' else name+'_'+method
        yield key,pd.DataFrame(dict(log2=dif.mean(1),base=n.mean(axis=1),
                     low=dif.min(1) if name=='adult' else np.nan,high=dif.max(1) if name=='adult' else np.nan))
        if method=='ratio':
            for i in range(half):
                # Paired WT omissions for adult. Matched *file* suffix and age for V2a, no assumed subject pairing.
                rem=[j for j in range(half) if j!=i]
                yield name+'_drop'+str(i+1),pd.DataFrame(dict(log2=dif[:,rem].mean(1),base=n.iloc[:,rem+[j+half for j in rem]].mean(1)))
def get(folder,geneinfo,mask,out=None):
    rows=[];counts=[];links=[]
    refs=dict(contrasts(folder,geneinfo,rows,counts))
    profile={};qc=[]
    genes=mask.index[mask]
    for key,t in refs.items():
        r=t.loc[t.index.isin(genes)&(t.base>=10)&t.log2.notna()].copy()
        center=r.log2.median()
        r['delta']=r.log2-center
        profile[key]=r.delta
        qc.append(dict(reference=key,available=len(t),eligible=len(r),center=center,
                       positive=r.delta.gt(0).sum(),negative=r.delta.lt(0).sum(),hox=sum(bool(HOX.fullmatch(g)) for g in r.index)))
        if key in REG+['P8_T']:
            for g,v in t.iterrows():
                if HOX.fullmatch(g):links.append(dict(reference=key,gene=g,eligible=g in r.index,**v.to_dict()))
    p=pd.DataFrame(profile)
    cr=[]
    for k,j in combinations(REG+['P8_T'],2):
        a=p[[k,j]].dropna()
        for flag in (True,False):
            b=a if flag else a[~a.index.map(lambda g:bool(HOX.fullmatch(g)))]
            u=b[k].values;v=b[j].values
            cr.append(dict(first=k,second=j,include_Hox=flag,n=len(b),rho=spearmanr(u,v).statistic,
                      cosine=np.dot(u,v)/(np.linalg.norm(u)*np.linalg.norm(v)),same=(u*v>0).sum()))
    if out:
        for name,xx in [('metadata',rows),('mapping',counts),('Hox',links),('quality',qc),('agreement',cr)]:
            save(out,'levels_'+name,xx)
    return p,refs
def basis(glia,folder):
    meta,_,raw=allsamples(glia,folder)
    _,mask,x=next(preprocessing(raw,meta,categories(glia,raw.index)))
    return meta,raw,mask,x
if __name__=='__main__':
    glia,folder,geneinfo,out=sys.argv[1:]
    _,_,mask,_=basis(glia,folder)
    p,_=get(folder,geneinfo,mask,out)
    print(p.reindex(['Hoxa5','Hoxc8','Hoxc9','Hoxa10','Hoxc10','Hoxd10'])[REG+['P8_T']].round(3))
