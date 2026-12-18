"""L13a/b/f. Link aggregate assays, tissue specificity and the earlier trial."""
from pathlib import Path
import sys,hashlib
import numpy as np,pandas as pd,openpyxl
from scipy import stats
BASE=Path(__file__).resolve().parent
sys.path.insert(0,str(BASE.parent/'hormones'))
from trial import setup, readtrial
INDEX=['SPINT3','EDDM3B','INSL3']
FOCUS=INDEX+['KLK3','ART3','MSTN','RGMA','EDA2R','PHOSPHO1','PROK1','CST3','SHBG','PRL']
BETWEEN=['NELL1','CFC1','CXCL13','SPOCK1','RTBDN','REN']+INDEX+['PRL']


def ukb(sun):
    s=openpyxl.load_workbook(sun,read_only=True,data_only=True)
    raw=[(r[0].split(':')[2],i,r[5],r[7],r[2],r[8])for i,r in enumerate(s['ST5'].values,1)
        if isinstance(r[0],str) and ':OID' in r[0]]
    t=pd.DataFrame(raw,columns=['oid','st5','male','sex_logp','age','bmi']).set_index('oid')
    assert len(t)==2729 and t.index.is_unique
    return t


def tissue(path):
    assert hashlib.sha256(Path(path).read_bytes()).hexdigest()=='10a737f01ee0bf87bed25a7aefa50d979ea450b4ba87275e0231621783eea064'
    a=pd.read_csv(path,sep='\t',low_memory=False)
    a=a[~a.Gene.duplicated(keep=False)].set_index('Gene')
    # Use only terms listed in the tissue-specific, not full expression, field.
    tk='RNA tissue specific nTPM'
    sk='RNA single cell type specific nCPM'
    t=pd.DataFrame(index=a.index)
    t['ensembl']=a.Ensembl
    for key in ['epididymis','seminal vesicle','prostate','testis','skeletal muscle']:
        t[key.replace(' ','_')]=a[tk].fillna('').str.contains('(?:^|;)'+key+':',regex=True)
    t['principal']=a[sk].fillna('').str.contains('Epididymal principal cells:',regex=False)
    t['enriched']=a['RNA tissue specificity'].isin(['Group enriched','Tissue enriched'])
    t['tract']=t[['epididymis','seminal_vesicle','prostate']].any(axis=1)
    return t


def assemble(sbma,sun,hpa,trial):
    d=setup(sbma,sun).set_index('name')
    d=d.join(ukb(sun),on='oid')
    a=readtrial(trial)
    t=tissue(hpa)
    d=d.join(t)
    d['rna']=d.ensembl.notna()
    for c in t.columns[1:]:d[c]=d[c].eq(True)
    d=d.join(a[1][['au1','estimate_CPA','estimate_SPIRO','adj.p.value_CPA','adj.p.value_SPIRO']])
    d['index_pair']=d.index.isin(INDEX[:2])
    d['arm_hits']=d.index.isin(BETWEEN)
    d['worst_t']=d[['nt','ut']].max(axis=1)
    d['worst_delta']=d[['ndelta','udelta']].max(axis=1)
    d['worst_q']=d[['nq','uq']].max(axis=1)
    d['male_rank']=d.male.rank(ascending=False)
    d['both_down']=d.worst_t<0
    d['intervention_down']=d.estimate_CPA.lt(0)&d.estimate_SPIRO.lt(0)
    d['both_trials']=d['adj.p.value_CPA'].lt(.05)&d['adj.p.value_SPIRO'].lt(.05)
    return d


def groups(d):
    out={'all':d,'HPA':d[d.rna],'male_pos':d[d.male>0]}
    for n in [10,30,100,300]:
        out['top_male_'+str(n)]=d.nlargest(n,'male')
    for field in ['tract','epididymis','seminal_vesicle','prostate','principal','testis','skeletal_muscle']:
        out[field]=d[d[field]]
        out[field+'_enriched']=d[d[field]&d.enriched]
    out['arm_hits']=d[d.arm_hits]
    out['trial_both_down']=d[d.intervention_down&d.both_trials]
    out['trial_both_down_male']=d[d.intervention_down&d.both_trials&(d.male>0)]
    return out


def profile(d,path):
    print('matches',d.male.count(),d.rna.sum(),d.au1.count(),'missing hits',set(BETWEEN)-set(d.index))
    rows=[]
    for name,v in groups(d).items():
        z=v[~v.index_pair]
        if name in ['arm_hits','principal','epididymis_enriched','tract_enriched','trial_both_down','top_male_10']:
            print(name,*v.index)
        vals=dict(group=name,n=len(v),two=v.index_pair.sum(),down=v.both_down.sum(),
             others_down=z.both_down.sum(),others_up=sum((z.nt>0)&(z.ut>0)),
             others_nih=z.ndelta.median(),others_ucl=z.udelta.median(),
             others_trial_measured=z.au1.count(),others_trial_down=z.intervention_down.sum(),
             others_trial_bh_down=sum(z.both_trials&z.intervention_down))
        rows.append(vals)
    r=pd.DataFrame(rows)
    print(r.iloc[:,:8].round(3).to_string(index=False))
    r.to_csv(path/'groups.csv',index=False,float_format='%.8g')
    rank=[]
    for k in FOCUS[:5]:
        row=d.loc[k]
        checks=['all','tract','principal','epididymis','top_male_100','arm_hits','trial_both_down']
        gs=groups(d)
        chosen={name:gs[name] for name in checks if k in gs[name].index}
        for n in [30,100]:
            bg=d[d.male.notna()&~d.index.isin(INDEX)]
            for label,keys in [('sex',['male']),('detect',['N','U','K','cv_pct']),
                     ('joint',['male','age','bmi','N','U','K','cv_pct']),
                     ('full',['male','age','bmi','N','U','K','cv_pct','nse','use'])]:
                for samepanel in [True,False]:
                    z=bg[bg.panel==row.panel]if samepanel else bg
                    diffs=(z[keys]-row[keys].astype(float))/bg[keys].std()
                    score=(diffs**2).sum(axis=1,min_count=len(keys))
                    zz=z.loc[score.dropna().nsmallest(n).index]
                    assert len(zz)==n
                    chosen[label+('_same' if samepanel else '')+'_'+str(n)]=pd.concat([d.loc[[k]],zz])
        for name,v in chosen.items():
            z=v.drop(index=k)
            r=dict(protein=k,group=name,n_incl=len(v),other_down=z.both_down.sum(),other_male_min=z.male.min(),other_male_max=z.male.max())
            for stat in ['ndelta','udelta','nt','ut','total','worst_delta','worst_t']:
                r[stat+'_rank']=v[stat].rank()[k]
            rank.append(r)
    a=pd.DataFrame(rank)
    print(a[(a.protein.isin(INDEX))&(a.group.isin(['all','sex_30','joint_30','full_same_30']))].round(3).to_string(index=False))
    a.to_csv(path/'ranks.csv',index=False,float_format='%.8g')
    mask=d.index.isin(FOCUS+BETWEEN) | d.principal |(d.tract&d.enriched)|(d.male_rank<=10)
    fields='oid nih ucl st3 st5 ensembl au1 panel N U K male male_rank ndelta nse nt np nq udelta use ut up uq estimate_CPA estimate_SPIRO principal epididymis seminal_vesicle prostate testis'.split()
    sub=d.loc[mask,fields].sort_values('male',ascending=False)
    print(sub[['male','N','U','K','ndelta','udelta','nt','ut']].round(3).head(20).to_string())
    sub.to_csv(path/'focal.csv',float_format='%.9g')


if __name__=='__main__':
    tab=assemble(*sys.argv[1:5])
    profile(tab,Path(sys.argv[5]))
