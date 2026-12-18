"""X02. Sensitivity to the biological reference. Run from any directory."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from reference import fetch, make_map, core, books, extra

PRIMARY=['W','D','T','Mveh','midWT']
EXTERNAL=['Mveh','midWT']

def normalize(a,method):
    """Use the same genes for each library's denominator."""
    u = pd.concat(a,axis=1,join='inner')
    cpm = u / u.sum() * 1e6
    if method=='medianRatio':
        nz = u.loc[u.gt(0).all(axis=1)]
        ref = np.exp(np.log(nz).mean(axis=1))
        factor = nz.div(ref,axis=0).median()
        # Express normalized values at ~1e6 typical library depth.
        cpm = (u/factor)*(1e6/np.median((u/factor).sum()))
    if method=='trimmed':
        lower = cpm.where(cpm.rank(ascending=False)>100).sum()
        cpm = cpm / lower * lower.median()
    floor = {'lowFloor':.05,'highFloor':2.0}.get(method,.5)
    tables = {}
    for k in a:
        df=cpm[k]
        ave=df.mean(axis=1)
        if method=='linear':
            tables[k]=ave
        elif method=='ranks':
            tables[k]=ave.rank(pct=True)
        elif method=='logFirst':
            tables[k]=np.log2(df+floor).mean(axis=1)
        else:
            tables[k]=np.log2(ave+floor)
    return pd.DataFrame(tables), cpm

def summarize(q,r,refs,method,context='primary',select=None):
    """Both displacement sign and a strict reduction in distance must hold per reference."""
    x = q.join(r,how='inner')
    if select is not None:
        x=x.loc[x.index.intersection(select)]
    groups={'total':x.type=='Totally rescued', 'partial':x.type=='Partially rescued','all':x.type.notna()}
    z=[]
    for group,mask in groups.items():
        part = x.loc[mask]
        passed,signs,closer,strong,close2 = [np.ones(len(part),dtype=bool) for j in range(5)]
        for b in refs:
            d,t = (part[k].to_numpy()-part[b].to_numpy() for k in ('D','T'))
            signs &= d*part.disease.to_numpy()>0
            closer &= np.abs(t)<np.abs(d)
            strong &= np.abs(d)>=1
            close2 &= np.abs(t)<1
        passed = signs & closer
        v = dict(context=context,method=method,baseline='+'.join(refs),list=group,
                 genes=len(q),eligible=len(part),same_disease_sign=signs.sum(),
                 closer=closer.sum(),pass_both=passed.sum())
        if method not in ('linear','ranks'):
            v.update(d_at_least_twofold=strong.sum(),
                     pass_and_d_twofold=(passed&strong).sum(),within_twofold_after=(passed&strong&close2).sum())
        if len(refs)==1:
            v.update(median_abs_D=np.median(abs(d)),median_abs_T=np.median(abs(t)))
        z.append(v)
    return z

def directions(q,r,ann,cpm):
    x = q.join(r,how='inner')
    moved = {}
    for b in ['W']+EXTERNAL:
        a=x.D-x[b]
        c=x['T']-x[b]
        moved[b]=(a*x.disease>0)&(abs(c)<abs(a))
    z= pd.DataFrame({'id':x.index,'symbol':ann.symbol.reindex(x.index).fillna(''),
                     'class':x.type.str.split().str[0],
                     'D_less_W':x.D-x.W, 'T_less_W':x['T']-x.W,
                     'D_less_Mveh':x.D-x.Mveh, 'T_less_Mveh':x['T']-x.Mveh,
                     'D_less_midWT':x.D-x.midWT, 'T_less_midWT':x['T']-x.midWT,
                     'pass_W':moved['W'],'pass_external':moved['Mveh']&moved['midWT'],
                     'min_group_CPM':pd.DataFrame({k:cpm[k].mean(axis=1) for k in PRIMARY[1:]}).min(axis=1).reindex(x.index)})
    return z.sort_index()

def calibrate(q,r,method):
    """Post hoc: compare untreated reference discrepancies, and check transfer with matched disease."""
    out=[]
    for label,ii in [('total',r.index[r.type=='Totally rescued']),('all',r.index),('genome',q.index[q[['midWT','Mveh']].min(axis=1)>=np.log2(1.5)])]:
        a=q.loc[q.index.intersection(ii)]
        for b in ('Mveh','midWT','youngWT','Fveh'):
            for k in ('W','D','T','Mveh','Fveh','midWT','midMut','youngWT','youngMut'):
                if k==b:continue
                v=(a[k]-a[b]).abs()
                out.append(dict(method=method,list=label,baseline=b,group=k,n=len(a),
                                 med_abs=v.median(),p90_abs=v.quantile(.9),twofold=v.ge(1).sum()))
    return out

def replay(folder,out):
    out.mkdir(exist_ok=True,parents=True)
    mp,ann=make_map(folder)
    a,info=core(folder,mp)
    info.groupby('group').agg(n=('genes','size'),input_tx=('input_tx','min'),mapped_tx=('mapped_tx','min'),
                              genes=('genes','min'),min_fraction=('fraction','min')).to_csv(out/'mapping.csv',float_format='%.8g')
    r=books(folder)
    main={k:a[k] for k in PRIMARY}
    rows,checks,contrast,loo=[],[],[],[]
    for method in ['meanCPM','lowFloor','highFloor','medianRatio','trimmed','logFirst','linear','ranks']:
        # Normalization for median ratios uses the five named primary groups only.
        q,cpm=normalize(main,method)
        for k in (['W'],['Mveh'],['midWT'],EXTERNAL):
            rows.extend(summarize(q,r,k,method))
        if method in ('meanCPM','medianRatio','ranks'):
            means=pd.DataFrame({k:cpm[k].mean(axis=1) for k in PRIMARY[1:]})
            for floor in (1,5):
                ii=means.index[means.min(axis=1)>=floor]
                rows.extend(summarize(q,r,EXTERNAL,method,'min_group_CPM_'+str(floor),ii))
        if method=='meanCPM':
            z=directions(q,r,ann,cpm)
            z.to_csv(out/'gene_distances.csv',index=False,float_format='%.7g')
            assert z.pass_external.sum() == rows[11]['pass_both']
            for g in PRIMARY:
                for j,col in enumerate(a[g].columns):
                    t=q.copy()
                    t[g]=np.log2(cpm[g].drop(columns=col).mean(axis=1)+.5)
                    for bs in (['W'], EXTERNAL):
                        for v in summarize(t,r,bs,method):
                            loo.append({**v,'omit_from':g,'rep':j+1})
    other=extra(folder)
    controls={'youngWT':a['youngWT'],'Fveh':a['Fveh'],**{k:v for k,v in other.items() if k.endswith('WT')}}
    for name,v in controls.items():
        q,_=normalize({**main,name:v},'meanCPM')
        rows.extend(summarize(q,r,[name],'meanCPM','additional'))
        rows.extend(summarize(q,r,EXTERNAL,'meanCPM','same_genes_as_'+name))
    # Calibrating comparisons have all 9 groups in the reference for ratio scaling.
    for method in ('meanCPM','medianRatio'):
        q,_=normalize(a,method)
        checks.extend(calibrate(q,r,method))
        for label,ii in [('total',r.index[r.type=='Totally rescued']),('all',r.index),('genome',q.index[q[['midWT','Mveh']].min(axis=1)>=np.log2(1.5)])]:
            v=q.loc[q.index.intersection(ii)]
            for d,b in [('midMut','midWT'),('youngMut','youngWT')]:
                for f in ('Mveh','Fveh','midWT','youngWT'):
                    if f==b:continue
                    true=v[d]-v[b]
                    ext=v[d]-v[f]
                    for cut in (0,.5,1):
                        ok=(true.abs()>cut)
                        same=(true*ext>0)&ok
                        contrast.append(dict(method=method,list=label,mutant=d,ownWT=b,external=f,
                                             abs_lfc_gt=cut,n=ok.sum(),same_sign=same.sum(),
                                             median_reference_error=(ext-true)[ok].abs().median()))
    for name,data in [('sensitivity',rows),('calibration',checks),('transfer',contrast),('omit_one',loo)]:
        pd.DataFrame(data).to_csv(out/(name+'.csv'),index=False,float_format='%.8g')

if __name__=='__main__':
    folder,out=map(Path,sys.argv[1:3])
    fetch(folder)
    replay(folder,out)
