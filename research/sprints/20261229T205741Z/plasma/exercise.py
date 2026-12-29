"""Independent human exercise responses for the 40 published SBMA blood markers.
Usage: after replicate.py, run python exercise.py CACHE [OUTPUT]. Tables only.
"""
from pathlib import Path
import numpy as np,pandas as pd,sys
from scipy.stats import false_discovery_control as bh
from crosswalk import HERE,source,save

def lookup(d,name,keys,where):
    z=d.copy()
    z['file_row']=z.index+where
    return z[z[name].isin(keys)].rename(columns={name:'Protein'})
def run(folder,out):
    screen=pd.read_csv(out/'joint_screen.csv').query('selected').set_index('Protein')
    panel=set(screen.index)
    x=source(folder,'42255_2026_1621_MOESM5_ESM.xlsx')
    a=pd.read_excel(x,sheet_name=['d','f','g','e'])
    d,f,g,e=[a[k] for k in 'dfge']
    # Separate model families. Check repeated gene labels before choosing assays.
    assert len(d)==5420 and d.Assay.nunique()==5416 and d.OlinkID.is_unique
    assert set(d[d.Assay.duplicated(False)].Assay)=={'GBP1','MAP2K1'}
    assert d[d['fdr.aov']<.05].Assay.nunique()==2156
    assert set(d.Assay)&panel==set(d.hgnc_symbol)&panel
    assert not ((d.Assay.isin(panel))&(d.Assay!=d.hgnc_symbol)).any()
    assert f.outcome.is_unique and len(f)==5416
    res=[];audit=[];aov=[]
    for cohort,site,col,id_,times,scale in [('cycling','d','Assay','OlinkID',['0','0.5','1','3','24'],'baseline SD'),('crossover_reference','f','outcome','outcome',['0','0.5','24'],'study SD'),('cycling_MS','e','Assay','Assay',['0','0.5','1','3','24'],'study SD')]:
        v=a[site]
        base=lookup(v,col,panel,2)
        p=v[['pval.exposure'+h for h in times]].to_numpy(float)
        assert np.isfinite(p).all()
        q_time=bh(p,axis=0)
        q_family=bh(p,axis=None).reshape(p.shape)
        if site=='f':assert np.max(abs(v[['pval.exposure'+h+'.adj' for h in times]].to_numpy()-q_time))<1.e-9
        for j,h in enumerate(times):
            audit.append(dict(source=site,h=h,tests=len(v),pass_by_time=(q_time[:,j]<.05).sum(),pass_pooled=(q_family[:,j]<.05).sum()))
            for i,r in base.iterrows():
                res.append(dict(Protein=r.Protein,setting=cohort,h=float(h),row=int(r.file_row),assay=v.at[i,id_],protein_id=r.get('UniProt'),
                        scale=scale,beta=r['beta.exposure'+h],se=r['se.exposure'+h],p=p[i,j],by_time=q_time[i,j],pooled=q_family[i,j]))
    for i,r in lookup(d,'Assay',panel,2).iterrows():
        aov.append(dict(Protein=r.Protein,assay=r.OlinkID,omnibus_p=r['pval.aov.t.factor'],reported_omnibus_q=r['fdr.aov'],cluster=r.cluster))
    save(aov,out,'cycling_omnibus')
    # Independently infer the duplicated time labels in tab g from tab f.
    # In tab f, group A is the reference, H and S are deviations from A.
    assert len(g)==9*len(f) and set(g.group)=={'A','H','S'}
    assert g.groupby(['outcome','group']).size().eq(3).all()
    g['seq']=g.groupby(['outcome','group']).cumcount()
    g['h']=g.seq.map({0:'0',1:'0.5',2:'24'})
    g['printed']=g.time_point
    print('Printed time labels:',g.groupby(['seq','printed']).size().to_dict())
    g['ref_from_f']=np.nan
    for name in ['A','H','S']:
        for h in ['0','0.5','24']:
            u=f.set_index('outcome')
            z=u['beta.exposure'+h]
            if name!='A':z=z+u['beta.exposure'+h+':group'+name]
            mask=g.group.eq(name)&g.h.eq(h)
            g.loc[mask,'ref_from_f']=g.loc[mask,'outcome'].map(z)
    g['error']=abs(g.beta-g.ref_from_f)
    assert g.error.notna().all()
    labels=g.groupby(['group','h','printed']).error.agg(['size','median','max',lambda a:(a<.00001).sum()]).reset_index()
    labels=labels.rename(columns={'<lambda_0>':'near_1e5'})
    save(labels,out,'replication_labels')
    print('tab g maximum differences',g.groupby('group').error.max().to_dict())
    g['by_time']=g.groupby(['group','h']).pval.transform(lambda x:bh(x))
    g['pooled']=bh(g.pval.to_numpy())
    v=lookup(g,'outcome',panel,2)
    for i,r in v.iterrows():
        # If coefficients differ after refitting, never infer time from magnitude alone.
        res.append(dict(Protein=r.Protein,setting='crossover_'+r.group,h=float(r.h),row=int(r.file_row),assay=r.Protein,
           scale='study SD',beta=r.beta,se=r.se,p=r.pval,by_time=r.by_time,pooled=r.pooled,printed=r.printed,
           tab_f_difference=r.error))
    # mmc2 has two header rows. All 4,789 test rows included for multiplicity.
    u=pd.read_excel(source(folder,'mmc2.xlsx'),sheet_name=1,header=None,skiprows=2,usecols=range(13))
    assert len(u)==4789
    for j,h in [(5,0),(9,1)]:
        assert np.allclose(2.**u[j],u[j+1])
        assert np.max(abs(bh(u[j+2])-u[j+3]))<1.e-8
        audit.append(dict(source='treadmill',h=h,tests=len(u),pass_by_time=(u[j+3]<.05).sum(),pass_pooled=np.nan))
        for i,r in u[u[1].isin(panel)].iterrows():
            res.append(dict(Protein=r[1],setting='treadmill',h=h,row=i+3,assay=r[0],protein_id=r[4],scale='log2',beta=r[j],fold=r[j+1],p=r[j+2],by_time=r[j+3],pooled=bh(u[[7,11]].to_numpy(),axis=None).reshape(-1,2)[i,h]))
    v=pd.DataFrame(res)
    v['q_used']=np.where(v.setting.isin(['treadmill','crossover_reference']),v.by_time,v.pooled)
    v['same_direction']=np.sign(v.beta)==np.sign(v.Protein.map(screen.NIH))
    v['fraction_of_smaller_SBMA']=np.where(v.scale.eq('log2'),np.sign(v.Protein.map(screen.NIH))*v.beta/v.Protein.map(screen.floor),np.nan)
    v['UCL_NIH_min']=v.Protein.map(screen.floor)
    save(v.sort_values(['Protein','setting','h','assay']),out,'activity')
    save(audit,out,'activity_denominators')
    rec=[]
    for (name,h),z in v.groupby(['setting','h']):
        for rule in ['q_used','by_time','pooled']:
            for key,names in [('all',panel),('large',set(screen.index[screen.bound>1]))]:
                z1=z[z.Protein.isin(names)].copy()
                if not len(z1):continue
                results=z1.groupby('Protein').agg(lo=('beta','min'),hi=('beta','max'),worst=(rule,'max'),same=('same_direction','all'))
                resp=results[results.worst<.05]
                rec.append(dict(setting=name,h=h,filter=rule,group=key,target=len(names),genes=len(results),rows=len(z1),up=' '.join(resp.index[resp.lo>0]),down=' '.join(resp.index[resp.hi<0]),same=' '.join(resp.index[resp.same]),missing=' '.join(sorted(names-set(results.index)))))
    save(rec,out,'activity_summary')
    # Check the interpretation of the Figure 3 variance column against known baselines.
    x=source(folder,'42255_2026_1621_MOESM22_ESM.xlsx')
    b=pd.read_excel(x,sheet_name='b_variance_scatter')
    c=pd.read_excel(x,sheet_name='c_individual_proteins')
    baseline=c[c.time_label.eq(-1)].groupby('Assay').NPX.agg(['size','mean','var']).join(b.set_index('Assay')[['Baseline_Variance','Residual_Variance']])
    assert np.allclose(baseline['var'],1)
    save(baseline.reset_index(),out,'scale_check')
    print('exercise rows',len(v))
if __name__=='__main__':
    run(sys.argv[1],Path(sys.argv[2]) if len(sys.argv)>2 else HERE/'results')
