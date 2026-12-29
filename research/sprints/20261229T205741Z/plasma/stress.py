"""Bound-based checks. Test the same labels, keeping participants as units of inference.
Assume ordinary two-group model in NIH for age check. UCL remains as supplied unless noted.
"""
import sys
from pathlib import Path
from scipy.stats import t,false_discovery_control
import numpy as np
import pandas as pd
from replicate import frame,WB,holm
from crosswalk import HERE,source,save

def stress(folder,out):
    a,b=frame(folder)
    n=len(a)
    p0=.05/(2*n)
    d=28
    q=1.2*np.sqrt(7.5*d/(14*(7.75**2+7.25**2)))
    # Verify analytic envelope by evaluating the maximizing direction on the unit circle.
    crit=t.isf(p0,27)
    g=crit*np.sqrt((d+q*q)/(d-1))
    r=q/np.hypot(q,g)
    assert abs(q*r+g*np.sqrt(1-r*r)-np.hypot(q,g))<1e-10
    v=a.Log2FoldChange
    w=b.Log2FoldChange
    ag=a.hit&b.hit&(v*w>0)
    rows=[];summaries=[]
    # The secondary median columns are deterministic recenterings. No inferential claim
    # applies after subtracting a randomly estimated median while holding SE fixed.
    for age,cap,center in [(False,False,False),(True,False,False),(True,True,False),(False,True,False),(False,False,True),(True,True,True)]:
        ca=np.hypot(q,g) if age else t.isf(p0,a.df)
        cb=t.isf(p0,np.minimum(b.df,17) if cap else b.df)
        x=v-v.median() if center else v
        y=w-w.median() if center else w
        l=np.maximum(np.minimum(x-ca*a.se,y-cb*b.se),np.minimum(-x-ca*a.se,-y-cb*b.se))
        if not age and not cap and not center:
            main=l
            dsel=ag|(l>0)
        for j in a.index[dsel]:
            rows.append(dict(Protein=j,published40=ag[j],age_envelope=age,cap_UCL_df_17=cap,subtract_site_median=center,
                            bound=l[j],nih_detection=a.AboveLOD[j],ucl_detection=b.AboveLOD[j]))
        for threshold in [-1,50,80]:
            z=np.minimum(a.AboveLOD,b.AboveLOD)
            keep=z.ge(threshold) if threshold==80 else z.gt(threshold)
            for target in [0,.25,.5,1]:
                k=keep & l.gt(target)
                summaries.append(dict(age_envelope=age,cap_UCL_df_17=cap,subtract_site_median=center,min_LOD=threshold,margin=target,n=k.sum(),names=' '.join(l[k].sort_values(ascending=False).index)))
    save(rows,out,'bound_stress');save(summaries,out,'sensitivity_counts')
    # Conditional NIH detection geometry. Only the total across both arms is recorded.
    unit=(30*a.AboveLOD/100)
    assert (unit[ag]-unit[ag].round()).abs().max()<1.e-7
    z=pd.DataFrame(dict(total=unit.round().astype(int),min_in_each=np.maximum(0,unit.round()-15).astype(int),
                      max_in_either=np.minimum(15,unit.round()).astype(int),bound=main))
    save(z.loc[dsel].reset_index(),out,'detection')
    # Afamin. Convert case-control contrast to pooled within-group SD units.
    af=a.loc['AFM']
    sy=af.se*np.sqrt(7.5);co=af.Log2FoldChange
    rows=[]
    def check(what,dx):
        rows.append(dict(assumption=what,abs_standardized_gap=dx,
           r_needed_to_zero=co/(sy*dx),lowest_log2=co-sy*dx,highest_log2=co+sy*dx))
    check('NIH rounded age upper',q/np.sqrt(7.5))
    check('group B dome IHTG equal weights',14/np.sqrt((14**2+3**2)/2))
    check('group B dome IHTG largest rounded',15/np.sqrt((13.5**2+2.5**2)/2))
    check('group B HOMA-IR equal weights',4.1/np.sqrt((4.8**2+1.7**2)/2))
    check('group B HOMA-IR largest rounded',4.2/np.sqrt((4.75**2+1.65**2)/2))
    for i in [.5,1,1.5,co/sy,2,2.5,3]:check('reference',i)
    save(rows,out,'afamin_sensitivity')
    print('AFM d',co/sy,'age upper q',q)
    f=pd.read_excel(source(folder,WB),sheet_name='Fig4',header=1)
    f['row']=f.index+3
    f=f[f.Protein.isin(a.index[ag])].copy()
    assert not f.duplicated(['Protein','Study','Trait']).any()
    assert len(f)==1120 and f.P.notna().all() and f.r.notna().all()
    assert (f[f.Study=='UCL'].r*f[f.Study=='UCL'].t<0).sum()==65
    f['max_lower']=f.Protein.map(main)
    f['stratum']=pd.cut(f.max_lower,[-np.inf,0,.5,1,np.inf],labels=['no_positive_bound','to_0.5','over_0.5_to_1','over_1'])
    f['p_Holm_40']=f.groupby(['Study','Trait']).P.transform(lambda p:holm(p.values))
    f['p_BH_40']=f.groupby(['Study','Trait']).P.transform(lambda p:false_discovery_control(p))
    f['p_Holm_all']=holm(f.P.values)
    f['p_BH_all']=false_discovery_control(f.P)
    f['r_t_same']=f.r*f.t>0
    f['sign_blood']=np.sign(f.Protein.map(v))
    f['signed_r']=f.r*f.sign_blood
    chosen=['6MWT','Stairs','Walking','Thigh.MRI.Muscle.Fat.Fraction','Creatine.Kinase','Creatinine.Kinase','Creatinine']
    save(f[f.Trait.isin(chosen)].sort_values(['Study','Trait','P']),out,'function_checks')
    s=[]
    for (site,trait),m in f.groupby(['Study','Trait']):
        for grp,sub in [('all40',m),('above_zero',m[m.max_lower>0]),('over_half',m[m.max_lower>.5]),('over_one',m[m.max_lower>1])]:
            s.append(dict(site=site,trait=trait,group=grp,n=len(sub),agreement_r_t=sub.r_t_same.sum(),
                median_signed_r=sub.signed_r.median(),min_r=sub.r.min(),max_r=sub.r.max(),min_p=sub.P.min(),best=sub.loc[sub.P.idxmin(),'Protein'],
                nominal=(sub.P<.05).sum(),holm40=(sub.p_Holm_40<.05).sum(),BH40=(sub.p_BH_40<.05).sum(),
                holm1120=(sub.p_Holm_all<.05).sum(),BH1120=(sub.p_BH_all<.05).sum()))
    save(s,out,'clinical_context')
if __name__=='__main__':
    out=Path(sys.argv[2]) if len(sys.argv)>2 else HERE/'results'
    out.mkdir(exist_ok=True,parents=True)
    stress(sys.argv[1],out)
