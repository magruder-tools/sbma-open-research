"""Compare the Korean screen with independent population sex differences.
HGNC snapshot is optional for replay, 38 mappings archived as ids.csv.
"""
from crosswalk import source,save,EIGHT,HERE
from pathlib import Path
import pandas as pd,numpy as np,sys
from scipy.stats import norm
def run(folder,out):
    ids=pd.read_csv(HERE/'ids.csv').rename(columns={'symbol':'gene','uniprot_ids':'UniProt'})
    screen=pd.read_csv(HERE/'choi.csv').merge(ids,on='gene',how='left',validate='one_to_one')
    assert screen.UniProt.nunique()==len(screen)==38
    h=Path(folder)/'hgnc_complete_set.txt'
    if h.exists():
        g=pd.read_csv(source(folder,h.name),sep='\t',usecols=['symbol','uniprot_ids','hgnc_id'])
        z=ids.merge(g,left_on='gene',right_on='symbol',validate='one_to_one')
        assert len(z)==38 and z.uniprot_ids.eq(z.UniProt).all() and z.hgnc_id_x.eq(z.hgnc_id_y).all()
    x=pd.read_excel(source(folder,'41467_2025_59034_MOESM3_ESM.xlsx'),sheet_name='S. Data2',header=1)
    # Three assignment schemes. Don't choose the most favorable assay.
    results=[];full=[];checks=[]
    for plat,k in [('OL','OlinkID'),('SL','SeqId')]:
        cols=['beta.'+plat,'beta.covars.'+plat,'pval.'+plat]
        d=x[['UniProt',k]+cols].dropna(subset=[k,cols[0]]).drop_duplicates()
        assert k=='OlinkID' and d[k].nunique()==2923 or k=='SeqId' and d[k].nunique()==4979
        # Orientation checks. KLK3 is higher in men, PZP higher in women.
        assert d.loc[d.UniProt.eq('P07288'),cols[0]].min()>0
        assert d.loc[d.UniProt.eq('P20742'),cols[0]].max()<0
        for u in ['P07288','P20742']:
            v=d.loc[d.UniProt.eq(u),cols[0]]
            checks.append(dict(platform=plat,uniprot=u,low=v.min(),high=v.max()))
        sel=screen.merge(d,on='UniProt',how='left').rename(columns={k:'assay',cols[0]:'male_beta',cols[1]:'with_covars',cols[2]:'nominal_p'})
        sel['platform']=plat
        full.append(sel)
        for gene,b in sel.groupby('gene',sort=False):
            row=dict(gene=gene,platform=plat,choi=b.iloc[0].field,named=gene in EIGHT,n=b.assay.nunique())
            for key in ['male_beta','with_covars']:
                c=b[key].dropna()
                if c.empty:continue
                direction=1 if row['choi']=='up' else -1
                row[key+'_min']=c.min();row[key+'_max']=c.max()
                row[key+'_agreement']='same' if (direction*c>0).all() else ('opposite' if (direction*c<0).all() else 'mixed')
                if key=='male_beta':
                    row['median']=c.median()
                    # Scale illustration ONLY. Standard normal error conditional on sex, no disease,
                    # no age differences or ties. Male fraction is 16/58 among controls.
                    row['sex_only_AUC_for_high']=16/58*.5+42/58*norm.cdf(c.median()/np.sqrt(2))
                    row['sex_only_z_for_high']=(row['sex_only_AUC_for_high']-.5)*np.sqrt(12*42*58/101)
            results.append(row)
    save(pd.concat(full),out,'sex_assays')
    m=pd.DataFrame(results);save(m,out,'sex_check')
    save(checks,out,'orientation')
    for name,v in m.groupby('platform'):
        print(name, v.male_beta_agreement.value_counts().to_dict(),v.with_covars_agreement.value_counts().to_dict())
        print(v[v.named][['gene','n','male_beta_min','male_beta_max','with_covars_min','with_covars_max']].round(2).to_string(index=False))
if __name__=='__main__':
    out=Path(sys.argv[2]) if len(sys.argv)>2 else HERE/'results'
    out.mkdir(exist_ok=True,parents=True)
    run(sys.argv[1],out)
