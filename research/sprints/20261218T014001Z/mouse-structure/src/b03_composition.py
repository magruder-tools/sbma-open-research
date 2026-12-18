"""Post hoc recovered composition and finite-sampling checks, no claims about tissue cell density."""
from common import *

def mock(good,total,target,rng,reps):
    # Each donor gives two nonoverlapping mock T subsets and one remaining reference set.
    rank=np.argsort(rng.random((reps,6)),axis=1)
    sizes=target[rank].reshape(reps,3,2)
    n1=sizes[:,:,0];n2=sizes[:,:,1]
    rem=total-n1-n2
    assert rem.min()>0
    a=rng.hypergeometric(good,total-good,n1)
    b=rng.hypergeometric(good-a,total-n1-good+a,n2)
    ref=(good-a-b)/rem
    treated=np.concatenate([a/n1,b/n2],axis=1)
    return treated,ref
def measures(t,m,obs):
    gap=t.mean(1)-m.mean(1)
    return dict(fraction_mean_negative=(gap<0).mean(),fraction_as_negative=(gap<=obs+1e-14).mean(),
                fraction_strict_lower=(t.max(1)<m.min(1)).mean(),
                median_gap=np.median(gap),gap_q025=np.quantile(gap,.025),gap_q975=np.quantile(gap,.975))
def main(a):
    data=pd.read_excel(source(a,'s010.xlsx'),header=3).iloc[:18].set_index('sample ID')
    panel=data.iloc[:,4:]
    assert panel.shape==(18,28) and panel.columns[0]=='MN_Chat' and panel.columns[16]=='VI_Slc6a5'
    df=pd.read_csv(a.out/'B03_motor_yield.tsv',sep='\t').set_index('animal')
    assert np.array_equal(panel.sum(axis=1),df.loc[panel.index,'all_retained'])
    rows=[];experiments=[]
    reps=100000
    for i,den in enumerate(['all_retained','neurons']):
        frac=panel.iloc[:,:(28 if i==0 else 17)].div(df[den],axis=0)
        t=frac.loc[df.index[df.group=='52_ASO']]
        for j,arm in enumerate(['52_M','52_W']):
            ref=frac.loc[df.index[df.group==arm]]
            for k in frac:
                x,y=t[k].to_numpy(),ref[k].to_numpy()
                rows.append(dict(denominator=den,reference=arm,cell=k,treatment_mean=x.mean(),reference_mean=y.mean(),
                     ratio=x.mean()/y.mean(),strict_lower=x.max()<y.min(),strict_higher=x.min()>y.max(),
                     min_treatment=x.min(),max_treatment=x.max(),min_ref=y.min(),max_ref=y.max(),
                     absolute_label_perm=perm(x,y)))
            rg=np.random.default_rng(np.random.SeedSequence([182955,i,j,230]))
            obs=t.MN_Chat.mean()-ref.MN_Chat.mean()
            tc=df.loc[t.index,'MN'].values;td=df.loc[t.index,den].values
            mc=df.loc[ref.index,'MN'].values;md=df.loc[ref.index,den].values
            prefix=dict(denominator=den,reference=arm,observed_gap=obs,reps=reps)
            x,y=mock(mc,md,td,rg,reps)
            experiments.append({**prefix,'method':'split_reference','depth':None,**measures(x,y,obs)})
            h=min(td.min(),md.min())
            tb=rg.hypergeometric(tc,td-tc,h,size=(reps,len(td)))/h
            mb=rg.hypergeometric(mc,md-mc,h,size=(reps,len(md)))/h
            experiments.append({**prefix,'method':'equal_observed','depth':h,**measures(tb,mb,obs)})
    write(a,'B03_composition',rows)
    write(a,'B03_composition_sensitivity',experiments)
if __name__=='__main__':main(args())
