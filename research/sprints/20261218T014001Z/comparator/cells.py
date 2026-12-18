"""X01. Are the profiles closer to cultures than to whole muscle?
Curated input selection and rank-based evaluation. All mouse data.
"""
import re,sys
from pathlib import Path
import numpy as np
import pandas as pd
from reference import fetch,make_map,core,extra,books

EXCLUDE=set("""Acta1 Ttn Ckm Myh1 Myh2 Myh4 Myh7 Neb Atp2a1 Tnnt3 Myl1 Ddx3y Eif2s3y Kdm5d Uty Xist
Pecam1 Cdh5 Vwf Kdr Adipoq Lep Lpl Ucp1 Pparg Alb Ttr Apoa1 Fga Fgb Col1a1 Col1a2 Col3a1 Pdgfra Dcn
Cd3d Cd68 Ptprc Cd74 Lyz2 Snap25 Syp Tubb3 Map2 Elavl3 Rbfox3 Nefl Gfap Mbp Aldh1l1 Slc17a7
Hbb-bs Hba-a1 Hbb-bt Hba-a2 Chga Chgb Scg2 Scg3 Prph Syt1 Phox2a Phox2b Tnni2 Ryr1 Casq1 Des
Kdm1a Prmt6 Ar Pvalb Myog Pax7 Sln Myod1 Musk Ncam1 Actb Hprt Eef1a1 Gapdh B2m Rplp0 Tbp Ppia
Mki67 Pcna Top2a Cdc45 Ccnb1 Ccnb2 Mcm2 Mcm3 Mcm4 Mcm5 Mcm6 Mcm7 Gins2 Tyms Rrm2 Rrm1
Fen1 Mcm10 Gmnn Ubr7 Rfc2 Rpa2 Pole2 Prim1 Uhrf1 Exo1 Dtl Blm Tipin E2f8 Clspn Rad51
Nasp Dscc1 Wdr76 Pola1 Msh2 Atad2 Slbp Ung Cdk1 Cdk2 Ccne2 Ccne1 Cenpf Cenpe Cenpa Cks1b Cks2
Birc5 Nusap1 Tpx2 Bubr1 Bub1 Bub1b Cdc20 Anln Ndc80 Kif2c Kif11 Kif20b Kif23 Kif14 Hmmr
Cenpt Tacc3 Cdca3 Cdca5 Cdca8 Ckap2 Ckap2l Ckap5 Racgap1 Cdca2 Psrc1 Ttk Dlgap5 Pttg1 Espl1
Kif4 Cenpm Cenpn Ncapg Ncapg2 Aurka Aurkb Ube2c Plk1 Kif15 Hjurp Smc4 Smc2 Ube2s Cdc25c
Cdc25a Ccna2 Stmn1 Foxm1 E2f1 E2f2 E2f3 Rbl1 Rbl2 Cdc6 Rrm2b Chaf1b Gtse1 Hmgb2 Hmgn2""".upper().split())

def sets(folder,a,b,ann):
    # One-to-one stable gene / symbol, case sensitive. Discard all ambiguous symbols.
    ann=ann.copy()
    ann=ann[ann.symbol.notna() & ann.symbol.ne('') & ~ann.symbol.duplicated(keep=False)]
    ann=ann[ann.chr.astype(str).isin([str(j) for j in range(1,20)]) & ann.biotype.eq('protein_coding') & ann.length.gt(0)]
    by_symbol=ann.reset_index(names='gene').set_index('symbol').gene
    data,meta={},[]
    def use(s,label,kind,x,key='id',units='counts'):
        if key=='id':
            x=x.copy()
            x.index=x.index.str.split('.',regex=False).str[0]
        else:
            assert key=='symbol'
            x=x.loc[x.index.isin(by_symbol.index)].copy()
            x.index=x.index.map(by_symbol)
        x=x.loc[~x.index.duplicated(keep=False)&x.index.isin(ann.index)].astype(float)
        assert x.shape[1]>0 and x.shape[0]>6000 and x.ge(0).all().all(),(label,x.shape)
        assert label not in data
        data[label]=x
        meta.append([label,int(s),kind,units,x.shape[1],x.shape[0]])
    def read(glob,sep=',',skip=False):
        (f,)=folder.glob(glob)
        return pd.read_csv(f,index_col=0,sep=sep,comment='#' if skip else None,low_memory=False,keep_default_na=False)
    for g in ['W','D','T']:use(193539,g,'query',a[g])
    use(221480,'WT_2mo','muscle',a['midWT'])
    use(202787,'vehicle_M','muscle',a['Mveh'])
    use(166655,'TA_166655','muscle',b['TAWT'])
    use(305395,'WT_52w','muscle',b['KI52wWT'])
    use(268106,'N2a_vehicle','neural',read('GSE268106*gz').filter(regex='^vehicle'),'symbol')
    use(335602,'N2a_initial','neural',read('GSE335602*gz','\t').filter(regex='^T0[.]'),'symbol')
    # The three distinct control conditions are kept visible in sensitivities.
    nsc=pd.concat([pd.read_csv(next(folder.glob(f'GSM{i}*gz')),sep='\t',index_col=0,header=None).iloc[:,0].rename(str(i))
                   for i in range(3579666,3579669)],axis=1,join='inner')
    use(125654,'NSC34','neural',nsc)
    use(190029,'C2_undiff','myoblast',read('GSE190029_undiff*gz').filter(regex='^1hno'),'symbol')
    use(190029,'C2_diff','myotube',read('GSE190029_diff*gz').filter(regex='^1hno'),'symbol')
    use(356281,'C2_vehicle','myoblast',read('GSE356281_gene_count*gz','\t').filter(regex='^Veh'))
    use(316686,'C2_b12','myotube',read('GSE316686*gz').filter(regex='^b12_'))
    use(351257,'NIH3T3','fibroblast',read('GSE351257*counts*gz','\t',True).filter(like='ctrl'),'symbol')
    # Young adult mouse atlas. All matched tissues, ages 3 and 6 months.
    am=read('GSE132040_MACA*gz')
    am=am[am['characteristics: age'].isin(['3','6'])]
    t=am['source name'].str.rsplit('_',n=1).str[0]
    path=next(folder.glob('GSE132040_19*gz'))
    tab=pd.read_csv(path,index_col=0,usecols=lambda c:c=='gene' or c.split('.')[0] in am.index,keep_default_na=False)
    tab.columns=tab.columns.str.split('.',regex=False).str[0]
    assert len(am)==197 and tab.shape[1]==197 and set(tab.columns)==set(t.index)
    for k in sorted(t.unique()):
        use(132040,'Atlas_'+k,'muscle' if k=='Limb_Muscle' else k,tab[t.index[t==k]],'symbol')
    use(264224,'N2a_P1','neural',read('GSE264224_Passage1*gz','\t').filter(regex='^P1Ctrl'),units='FPKM')
    use(252533,'C2_AR24Q','myotube',read('GSE252533*gz').filter(regex='^AR24Q_'),units='FPKM')
    med=read('GSE72165*gz','\t')
    for key,kind in [('AM','adrenal_medulla'),('CB','carotid_body')]:
        use(72165,kind,kind,med.filter(regex='^'+key+' #'),'symbol','RPKM')
    groups=pd.DataFrame(meta,columns=['label','study','kind','units','n','eligible']).set_index('label')
    return data,groups,ann

def rank_data(data,meta,ann,exclude,mask,length):
    """Use per-library shares then group mean ranks on one common set."""
    included=meta.index if length else meta.index[meta.units.eq('counts')]
    ids=sorted(set.intersection(*(set(data[n].index) for n in included)))
    if mask!='none':
        ids=[i for i in ids if ann.at[i,'symbol'].upper() not in EXCLUDE and
             not re.match('^(RPL|RPS|MRPL|MRPS|HIST[1-4]|MT-)',ann.at[i,'symbol'].upper())]
    if mask=='no674':
        ids=[i for i in ids if i not in exclude]
    means,per={},{}
    for name in included:
        d=data[name].loc[ids].copy()
        if length and meta.at[name,'units']=='counts':
            d=d.div(ann.length.loc[ids],axis=0)
        d=d/d.sum()
        means[name]=d.mean(axis=1)
        per[name]=d.rank(pct=True)
    profiles=pd.DataFrame(means).rank(pct=True)
    return profiles,per

def score(data,meta,ann,claims,out):
    """Primary association is profile Spearman's rho. Marker set is entirely reference-derived."""
    out.mkdir(exist_ok=True,parents=True)
    meta.to_csv(out/'profiles.csv')
    rows,cv,by_lib,markout=[],[],[],[]
    valid={'myoblast','myotube','muscle','neural'}
    for length in [False,True]:
        for mask in ['none','masked','no674']:
            q,each=rank_data(data,meta,ann,claims.index,mask,length)
            base=dict(units='length' if length else 'counts',mask=mask,genes=len(q))
            ref=q.columns[meta.loc[q.columns].kind!='query']
            byclass=meta.loc[ref,'kind']
            bystudy=meta.loc[ref,'study']
            rho=q.corr()
            def rank_correlation(test,available):
                rs=rho[test].loc[available]
                family=rs.groupby(byclass.loc[available]).mean().sort_values(ascending=False)
                return dict(nearest=rs.idxmax(),nearest_kind=byclass[rs.idxmax()],nearest_r=rs.max(),
                            top_mean_kind=family.index[0],top_mean_r=family.iloc[0],next_mean_kind=family.index[1],
                            next_mean_r=family.iloc[1])
            def panel(available,log_genes=False):
                # Select 75 genes per reproducible class with largest positive difference of
                # mean within-profile percentile from the most competitive alternative class.
                vec=q[available].T.groupby(byclass.loc[available]).mean().T
                bank={}
                for k in sorted(valid):
                    one=vec[k]-vec.drop(columns=k).max(axis=1)
                    markers=one.sort_values(ascending=False,kind='stable').index[:75]
                    bank[k]=markers
                    if log_genes:
                        markout.extend(dict(**base,kind=k,gene=g,symbol=ann.at[g,'symbol'],margin=one[g]) for g in markers)
                # Percentile enrichment of each reference-only panel in a held-out sample.
                return pd.DataFrame({k:q.loc[v].mean() for k,v in bank.items()})
            full=panel(ref,True)
            # Train markers once per leave-one-study-out fold.
            hold={}
            for name in q.columns:
                study=int(meta.at[name,'study'])
                kind=meta.at[name,'kind']
                if kind not in valid|{'query'}:continue
                available=ref[bystudy.ne(study)]
                if kind=='query':scoremat=full
                else:
                    if study not in hold:hold[study]=panel(available)
                    scoremat=hold[study]
                best=scoremat.loc[name].idxmax()
                cv.append(dict(**base,test=name,study=study,truth=kind,
                               **rank_correlation(name,available),marker_choice=best,
                               **{k+'_score':scoremat.at[name,k] for k in sorted(valid)}))
                if kind!='query':continue
                for z in ref:
                    rows.append(dict(**base,query=name,reference=z,kind=byclass[z],r=rho.at[name,z]))
                mat=each[name].to_numpy()
                lib=np.corrcoef(mat.T,q[ref].to_numpy().T)[:mat.shape[1],mat.shape[1]:]
                for j,line in enumerate(lib):
                    sims=pd.Series(line,index=ref)
                    fam=sims.groupby(byclass).mean().sort_values(ascending=False)
                    by_lib.append(dict(**base,query=name,library=j+1,nearest=sims.idxmax(),
                                       nearest_kind=byclass[sims.idxmax()],nearest_r=sims.max(),
                                       top_mean_kind=fam.index[0],top_mean_r=fam.iloc[0]))
    for nm,d in [('resemblance',rows),('held_out',cv),('per_library',by_lib),('panel',markout)]:
        pd.DataFrame(d).to_csv(out/(nm+'.csv'),index=False,float_format='%.8g')
if __name__=='__main__':
    folder,out=map(Path,sys.argv[1:3])
    fetch(folder)
    fetch(folder,'cell_inputs.csv')
    mp,ann=make_map(folder)
    a,info=core(folder,mp)
    data,meta,ann=sets(folder,a,extra(folder),ann)
    score(data,meta,ann,books(folder),out)
