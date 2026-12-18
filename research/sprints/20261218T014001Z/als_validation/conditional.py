"""P52b–d. Whole-person influence and resampling for conditional AUC differences."""
from nuisance import *
PRIMARY=[('fixed','NEFL'),('fixed','tube_precision'),('rf','clinical'),('rf','common10'),
         ('rf','panel16_clinical'),('rf','panel17_clinical'),('logit','panel17_clinical'),
         ('rf','panel17_std'),('logit','common10'),('logit','sbma40')]
LABELS=['_'.join(k)for k in PRIMARY]


def boot(y,p,name,seed,b=5000,selected=PRIMARY):
    rng=np.random.default_rng(seed)
    a,c=[y.loc[y.case==j]for j in [1,0]]
    m,n=len(a),len(c)
    af=p.loc[a.index,selected].to_numpy();cf=p.loc[c.index,selected].to_numpy()
    vals=(af[:,None,:]>cf[None,:,:])+.5*(af[:,None,:]==cf[None,:,:])
    # Whole-person bootstrap resamples all contributions together within diagnosis.
    u=rng.multinomial(m,np.ones(m)/m,size=b).astype(float)
    v=rng.multinomial(n,np.ones(n)/n,size=b).astype(float)
    take=np.ones((m,n),bool)
    rows=[]
    for tag,x in [('pooled',None),('tube','tube'),('sex_tube','sex'),('sex_plate','plate'),('sex_plate_split','split')]:
        if x:take&=(a[x].to_numpy()[:,None]==c[x].to_numpy())
        if not take.any():continue
        for nm,mask in [(tag,take)]+([('cross_tube',~take)]if tag=='tube'else []):
            if not mask.any():continue
            pairs=mask.sum()
            mr,nr=mask.any(axis=1).sum(),mask.any(axis=0).sum()
            if min(mr,nr)<10:continue
            point=vals[mask].mean(axis=0)
            delta=point-point[0]
            resid=(vals-vals[:,:,[0]]-delta)*mask[:,:,None]
            se=np.sqrt((resid.sum(axis=0)**2).sum(axis=0)*n/(n-1)+
                       (resid.sum(axis=1)**2).sum(axis=0)*m/(m-1))/pairs
            den=np.einsum('ij,ij->i',u @ mask,v)
            for i,alg in enumerate(selected):
                gap=vals[:,:,i]-vals[:,:,0]
                num=np.einsum('ij,ij->i',u @ (gap*mask),v)
                dist=num[den>0]/den[den>0]
                q=np.quantile(dist,[.025,.975])
                rows.append(dict(set=name,match=nm,model='_'.join(alg),cases=mr,controls=nr,pairs=pairs,
                         auc=point[i],nefl=point[0],diff=delta[i],se=se[i],approx_lo=delta[i]-1.96*se[i],
                         approx_hi=delta[i]+1.96*se[i],replicates=len(dist),pctlo=q[0],pcthi=q[1]))
    return rows


def compare(y,p,out):
    rows=[]
    u=y[y.split!='Training']
    tests=[('Testing',u[u.split=='Testing']),('Extra',u[u.split=='External_Set_1']),
       ('Evaluation',u),('EDTA',u[u.tube=='EDTA']),('Neurological',u[(u.tube=='EDTA')&(u.diagnosis!='Healthy_control')]),
       ('Healthy',u[u.diagnosis!='Neurological_control']),('Heparin',u[u.tube=='HEPARIN'])]
    for j,(name,z) in enumerate(tests):
        rows.extend(boot(z,p,name,5150+j))
    r=pd.DataFrame(rows)
    prior=pd.read_csv(out/'differences.csv')
    base=prior[(prior.split=='Testing')&(prior.group=='All')&(prior.a=='rf_panel17_clinical')&(prior.b=='fixed_NEFL')].iloc[0]
    a=r[(r['set']=='Testing')&(r['match']=='pooled')&(r.model=='rf_panel17_clinical')].iloc[0]
    assert abs(base['diff']-a['diff'])<1e-7 and abs(base.se-a.se)<1e-7
    print(r[(r.model=='rf_panel17_clinical')&r['match'].isin(['pooled','tube','cross_tube','sex_tube','sex_plate'])][
      ['set','match','cases','controls','pairs','auc','nefl','diff','se','pctlo','pcthi']].round(4).to_string(index=False))
    r.to_csv(out/'increment.csv',index=False,float_format='%.8g')


if __name__=='__main__':
    f,out=sys.argv[1:]
    y,v,s,shared=tables(f)
    compare(y,score(y,v,s,shared),Path(out))
